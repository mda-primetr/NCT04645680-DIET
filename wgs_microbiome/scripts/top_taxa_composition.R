library(phyloseq)
library(dplyr)
library(microViz)


physeq <- readRDS("data/phyloseq_unrarefied.rds") 

# Extract metadata
metadata <- physeq %>%
  sample_data() %>%
  data.frame()




# Top taxa plot ----

## Prepare data ----
# Convert abundances to proportions 
abun_df <- physeq %>%
  tax_glom(taxrank = "species") %>%
  microbiome::transform("compositional") %>%
  ps_melt() 

# Filter timepoints and only include spp with abundances over 0
abun_df_filtered <- abun_df %>%
  #filter(timepoint %in% c( "EQU", "W4", "W6"))%>%
  #filter(week >= 0, week <= 6) %>%
  filter(!is.na(timepoint_sub)) %>%
  filter(Abundance > 0) 

# Calculate overall abundance of all species
pooled_abun_df_filtered <- abun_df_filtered %>%
  group_by(species) %>%
  summarise(overall_abun = sum(Abundance)) %>%
  arrange(desc(overall_abun)
  )

# Specify levels of timepoint_sub 
timepoint_sub_levels <- c("EOI", "MOI", "RI", "SCRN")
# Build a sample-level ordering that gives repeated timepoints (per patient)
# a letter suffix, ordered by their `days` value
sample_order_df <- abun_df_filtered %>%
  distinct(patient, timepoint_sub, days, sample) %>%
  # mutate(timepoint = factor(timepoint, levels = c("EQU", "W1", "W2", "W3", "W4", "W5", "W6"))) %>%
  mutate(timepoint_sub = factor(timepoint_sub,
                                levels = timepoint_sub_levels)) %>%
  arrange(patient, timepoint_sub, days) %>%
  group_by(patient, timepoint_sub) %>%
  ungroup()



# Get list of top 25 species
top_spp <- pooled_abun_df_filtered %>%
  filter(!grepl("LKT", species)) %>%
  slice_max(overall_abun, n = 25) %>%
  pull(species)


# Pool together all taxa not in top 25
abun_df_filtered_wrangled <- abun_df_filtered %>%
  mutate(species = factor(
    ifelse(species %in% top_spp, species, "Other"))
  ) %>%
  mutate(timepoint_sub = factor(timepoint_sub,
                                levels = timepoint_sub_levels))




# Reorder the 'species' factor to make sure 'Other' is at the top of the stack
abun_df_filtered_wrangled$species <- factor(
  abun_df_filtered_wrangled$species,
  levels = c("Other", sort(setdiff(unique(abun_df_filtered_wrangled$species), "Other")))
)
# Define color palette for plot (grey95 + 30 taxa colors)
species_colors <- c(
  "grey95",
  # Okabe-Ito (8 colors, color-blind safe core)
  "#E69F00", "#56B4E9", "#009E73", "#F0E442",
  "#0072B2", "#D55E00", "#CC79A7", "#000000",
  # Paul Tol "muted" (9 colors, designed for color-blind viewers)
  "#CC6677", "#332288", "#DDCC77", "#117733", "#88CCEE",
  "#882255", "#44AA99", "#999933", "#AA4499",
  # Lighter and darker variants
  "#F4C77B", "#9ECAE9", "#7FCFB4", "#F1A27A",
  "#6C5CAE", "#B5B5E0", "#8C510A", "#661100",
  # Extra colors to reach 30 taxa
  "#E7B1D1", "#1F4E5F", "#B8D98D", "#A6761D", "#7F7F7F"
)




## Create plot ----

library(ggh4x)


abun_df_filtered_wrangled_hor <- abun_df_filtered %>%
  mutate(species = factor(
    ifelse(species %in% top_spp, species, "Other"))
  ) %>%
  mutate(timepoint_sub = factor(timepoint_sub,
                                levels = c("SCRN", "RI", "MOI", "EOI")))

# Reorder the 'species' factor so 'Other' is at the top of the stack
abun_df_filtered_wrangled_hor$species <- factor(
  abun_df_filtered_wrangled_hor$species,
  levels = c("Other", sort(setdiff(unique(abun_df_filtered_wrangled_hor$species), "Other")))
)

top_taxa_plot_horizontal <- abun_df_filtered_wrangled_hor %>%
  ggplot(aes(x = timepoint_sub, y = Abundance, fill = species)) +
  geom_bar(stat = "identity", position = "stack") +
  facet_nested(~ arm + patient,
               scales = "free_x",
               space = "free_x") +
  labs(x = "Timepoint", y = "Relative Abundance", fill = "species") +
  scale_fill_manual(values = species_colors) +
  theme_classic() +
  theme(legend.position = "bottom",
        legend.title = element_text(size = 18),
        legend.text = element_text(size = 18),
        strip.text = element_text(size = 14),
        axis.text.x = element_text(angle = 90, hjust = 1, size = 11),
        axis.title = element_text(size = 14)) +
  scale_y_continuous(breaks = seq(from = 0, to = 1, by = 0.2))

top_taxa_plot_horizontal


# Uncomment to save
# pdf("output/figures/taxa/composition/top_taxa_plot_horizontal.pdf", width = 30, height = 11)
# print(top_taxa_plot_horizontal)
# dev.off()




## Taxa of interest plots ----

## Prepare data ----
taxa_of_interest <- read.csv("data/immunotherapy_bacteria_of_interest.csv") %>%
  dplyr::select(Bacteria) %>%
  pull()

tax_of_int_abun <- abun_df %>%
  filter(!is.na(timepoint_sub)) %>%
  mutate(timepoint_sub = factor(timepoint_sub,
                                levels = c("SCRN", "RI", "MOI", "EOI"))) %>%
  group_by(timepoint_sub, arm, species) %>%
  summarise(avg_abun = mean(Abundance), .groups = "drop") %>%
  filter(species %in% taxa_of_interest)

## Create plot ----
tax_of_interest_plot <- ggplot(tax_of_int_abun, aes(x = timepoint_sub, y = avg_abun, fill = species)) +
  geom_bar(stat = "identity", position = "stack") +
  facet_wrap(~ arm) +
  scale_fill_manual(values = c(RColorBrewer::brewer.pal(12, "Paired"),
                               RColorBrewer::brewer.pal(8, "Dark2"))) +
  labs(x = "Timepoint", y = "Relative Abundance", fill = "species") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  theme_classic(base_size = 10) +
  labs(y = "Average relative abundance") +
  theme(legend.position = "bottom")

tax_of_interest_plot

# Uncomment to save
# ggsave("output/figures/taxa/composition/tax_of_interest_comp.pdf",
#        tax_of_interest_plot,
#        height = 5,
#        width = 7.6)