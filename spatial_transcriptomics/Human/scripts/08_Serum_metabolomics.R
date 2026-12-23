# ┌────────────────────────────────────────────────────────────────────────────────┐
# │ Load files                                                                     │
# └────────────────────────────────────────────────────────────────────────────────┘

library(here)
source(here::here("src", "Libraries.R")) # Libraries
source(here::here("src", "Functions.R")) # Shared functions across R. scripts

# Create folder
dir.create(here::here("output", "figures", "metabolomics"),
  recursive = TRUE, showWarnings = FALSE
)

# Random seed for reproducibility
set.seed(42)

# ┌────────────────────────────────────────────────────────────────────────────────┐
# │ Load serum metabolomics results computed in metabolimics section               │
# └────────────────────────────────────────────────────────────────────────────────┘

serum_metabolomics <- read_excel(here::here(
  "metabolomics",
  "results_serum_metab_all_comparisons.xlsx"
)) %>%
  filter(grepl("^arm_|_vs_SCRN$", comparison)) %>%
  mutate(comparison = sub("_vs_SCRN$", "", comparison)) %>%
  separate(comparison, into = c("group", "timepoint"), sep = "_(?=[^_]+$)", remove = FALSE) %>%
  mutate(timepoint = recode(timepoint, SCRN = "SC")) %>%
  select(metabolite = taxon, group, timepoint, log2FoldChange, pvalue)

# Metabolite selection criteria:
# 1) High fiber vs Control at EOI: nominal p < 0.05 and |log2FC| >= 0.58
# but not at SC (main filter)
# 2) Within arm increase from SC at MOI or EOI (nominal p < 0.1);
# indolepropionate kept as an exception (barely missed the nominal p < 0.1 cutoff)
# 3) No ** metabolites
# 4) No exogenous / non-diet metabolites

# Exogenous / non-diet metabolites
exclude <- c(
  "2-acetamidophenol sulfate", "saccharin", "eugenol sulfate",
  "salicylate", "caffeate", "quinate"
)

# Metabolites that increase within arm at MOI or EOI
within_group <- serum_metabolomics %>%
  filter(
    group != "arm", timepoint %in% c("MOI", "EOI"),
    (pvalue < 0.1 & log2FoldChange > 0) |
      metabolite == "indolepropionate"
  )

# Top per arm by abs(log2FC) at EOI
selected_metabolites <- serum_metabolomics %>%
  filter(group == "arm", timepoint %in% c("SC", "EOI")) %>%
  pivot_wider(
    id_cols = metabolite, names_from = timepoint,
    values_from = c(log2FoldChange, pvalue)
  ) %>%
  filter(
    pvalue_EOI < 0.05, abs(log2FoldChange_EOI) >= 0.58,
    !(pvalue_SC < 0.05) %in% TRUE,
    !str_detect(metabolite, fixed("**"))
  ) %>%
  mutate(diet = if_else(log2FoldChange_EOI > 0, "High_fiber", "Control")) %>%
  slice_max(abs(log2FoldChange_EOI), n = 15, by = diet, with_ties = FALSE) %>%
  arrange(desc(log2FoldChange_EOI)) %>%
  filter(!metabolite %in% exclude) %>%
  semi_join(within_group, by = join_by(metabolite, diet == group))

# ┌────────────────────────────────────────────────────────────────────────────────┐
# │ Stylize metabolite names                                                       │
# └────────────────────────────────────────────────────────────────────────────────┘

metabolite_labels <- expression(
  "alliin",
  italic(S) * "-allylcysteine",
  italic(S) * "-methylcysteine sulfoxide",
  "indolepropionate",
  "4-methoxyphenol sulfate",
  "2-aminophenol sulfate",
  italic(S) * "-methylcysteine",
  "pipecolate",
  italic(trans) * "-3,4-methyleneheptanoate",
  italic(S) * "-adenosylhomocysteine (SAH)",
  "Ceramide(d18:2/18:0)*",
  "glucuronide of " * C[10] * H[18] * O[2] * " (1)*"
)

# ┌────────────────────────────────────────────────────────────────────────────────┐
# │ Heatmap                                                                        │
# └────────────────────────────────────────────────────────────────────────────────┘
make_heatmap(serum_metabolomics, selected_metabolites, metabolite_labels, "serum")
