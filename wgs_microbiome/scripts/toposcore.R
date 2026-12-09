library(phyloseq)
library(tidyverse)
library(readxl)

# Load data ----
physeq <- readRDS("data/phyloseq_unrarefied.rds")

metadata <- physeq %>%
  sample_data() %>%
  data.frame()

# Toposcore signatures, with names updated to match the database ----
topo_spp <- read_xlsx("data/Toposcore_species.xlsx") %>%
  distinct(species, Signature) %>%
  mutate(species = dplyr::recode(species,
                                 "Enterocloster aldensis"              = "Enterocloster aldenensis",
                                 "Lactobacillus vaginalis"             = "Limosilactobacillus vaginalis",
                                 "Mediterraneibacter butyricigens"     = "Mediterraneibacter butyricigenes",
                                 "Clostridiales unclassified SGB15145" = "Lawsonibacter SGB15145"
  ))


## Published denominators: number of species in each signature ----
N1_pub <- sum(topo_spp$Signature == "sig1")
N2_pub <- sum(topo_spp$Signature == "sig2")

## Convert to relative abundance before glomming, then melt ----
ps_melted <- physeq %>%
  transform_sample_counts(function(x) (x / sum(x)) * 100) %>%
  tax_glom(taxrank = "species", NArm = TRUE) %>%
  psmelt() %>%
  mutate(species = gsub("s__", "", species),
         species = gsub("_", " ", species)) %>%
  filter(Abundance > 0)

## Signature species counts per sample ----
sig_counts <- ps_melted %>%
  inner_join(topo_spp, by = "species") %>%
  group_by(sample) %>%
  summarize(n_sig1 = sum(Signature == "sig1"),
            n_sig2 = sum(Signature == "sig2"),
            .groups = "drop")

## Akkermansia muciniphila relative abundance per sample ----
akk <- ps_melted %>%
  filter(species == "Akkermansia muciniphila") %>%
  select(sample, Abundance)

## Classification helper ----
classify <- function(score, akk_abund) {
  cat <- case_when(
    score >= 0.7911 ~ "sig2",
    score > 0.5351  ~ "Grayzone",
    TRUE            ~ "sig1"
  )
  case_when(
    cat == "Grayzone" & akk_abund > 0 & akk_abund < 4.8 ~ "sig2",
    cat == "Grayzone"                                   ~ "sig1",
    TRUE                                                ~ cat
  )
}

## Calculate toposcores ----
topos_df <- metadata %>%
  select(sample, patient, week, timepoint_sub, arm) %>%
  left_join(sig_counts, by = "sample") %>%
  left_join(akk, by = "sample") %>%
  mutate(
    across(c(n_sig1, n_sig2, Abundance), ~ replace_na(.x, 0)),
    toposcore = (n_sig2 / N2_pub - n_sig1 / N1_pub + 1) / 2,
    sig       = factor(classify(toposcore, Abundance), levels = c("sig1", "sig2"))
  )

## Grouped timepoint stacked barplot ----
bar_df <- topos_df %>%
  filter(!is.na(timepoint_sub)) %>%
  count(arm, timepoint_sub, sig) %>%
  group_by(arm, timepoint_sub) %>%
  mutate(prop = n / sum(n)) %>%
  ungroup()

topo_bar_tsub <- ggplot(bar_df, aes(x = timepoint_sub, y = prop, fill = sig)) +
  geom_col(color = "white", width = 0.8) +
  facet_wrap(~ arm, scales = "free_x") +
  scale_fill_manual(values = c(sig1 = "#E69F00", sig2 = "#0072B2")) +   # Okabe-Ito
  scale_y_continuous(labels = scales::percent, breaks = seq(0, 1, 0.25),
                     expand = c(0, 0)) +
  labs(x = "Timepoint (grouped)", y = "Proportion of samples", fill = "Toposcore\nsignature") +
  theme_classic()

topo_bar_tsub

# Save session info
writeLines(capture.output(sessionInfo()), "output/session_info/toposcore_sessionInfo.txt")
# Uncomment to save
#ggsave("output/figures/topo_bar_timepoint_sub.pdf", topo_bar_tsub, height = 4, width = 5.8)