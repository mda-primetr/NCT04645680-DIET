# ┌────────────────────────────────────────────────────────────────────────────────┐
# │ Load files                                                                     │
# └────────────────────────────────────────────────────────────────────────────────┘

library(here)
source(here::here("src", "Libraries.R")) # Libraries
source(here::here("src", "Functions.R")) # Shared functions across R. scripts

# Random seed for reproducibility
set.seed(42)

# ┌────────────────────────────────────────────────────────────────────────────────┐
# │ Load stool metabolomics results computed in metabolimics section               │
# └────────────────────────────────────────────────────────────────────────────────┘

stool_metabolomics <- read_excel(here::here(
  "metabolomics",
  "results_stool_metab_all_comparisons.xlsx"
)) %>%
  filter(grepl("^arm_|_vs_SCRN$", comparison)) %>%
  mutate(comparison = sub("_vs_SCRN$", "", comparison)) %>%
  separate(comparison, into = c("group", "timepoint"), sep = "_(?=[^_]+$)", remove = FALSE) %>%
  mutate(timepoint = recode(timepoint, SCRN = "SC")) %>%
  select(metabolite = taxon, group, timepoint, log2FoldChange, pvalue)

# Metabolite selection criteria:
# 1) High fiber vs Control at EOI: nominal p < 0.05 and |log2FC| >= 0.58, but not at SC
# 2) Within arm increase from SC at MOI or EOI (nominal p < 0.1)
# 3) No ** metabolites
# 4) No exogenous / non-diet metabolites

# Excluded metabolites
exclude <- c(
  "2-acetamidophenol sulfate", "saccharin", "eugenol sulfate",
  "salicylate", "caffeate", "quinate"
)

# Metabolites that increase within arm at MOI or EOI
within_group <- stool_metabolomics %>%
  filter(group != "arm", timepoint %in% c("MOI", "EOI"), pvalue < 0.1, log2FoldChange > 0)

# Top per arm by abs(log2FC) at EOI
selected_metabolites <- stool_metabolomics %>%
  filter(
    group == "arm", timepoint %in% c("SC", "EOI"),
    !str_detect(metabolite, fixed("**"))
  ) %>%
  pivot_wider(id_cols = metabolite, names_from = timepoint, values_from = c(log2FoldChange, pvalue)) %>%
  filter(pvalue_EOI < 0.05, abs(log2FoldChange_EOI) >= 0.58, coalesce(pvalue_SC, 1) >= 0.05) %>%
  mutate(diet = if_else(log2FoldChange_EOI > 0, "High_fiber", "Control")) %>%
  slice_max(abs(log2FoldChange_EOI), n = 15, by = diet, with_ties = FALSE) %>%
  arrange(desc(log2FoldChange_EOI)) %>%
  filter(!metabolite %in% exclude) %>%
  semi_join(within_group, by = join_by(metabolite, diet == group))

# ┌────────────────────────────────────────────────────────────────────────────────┐
# │ Stylize metabolite names                                                       │
# └────────────────────────────────────────────────────────────────────────────────┘
metabolite_labels <- as.expression(gsub("-", "\u00ad", selected_metabolites$metabolite))

# ┌────────────────────────────────────────────────────────────────────────────────┐
# │ Heatmap                                                                        │
# └────────────────────────────────────────────────────────────────────────────────┘
make_heatmap(stool_metabolomics, selected_metabolites, metabolite_labels, "stool")
