library(phyloseq)
library(dplyr)
library(microViz)
library(ggplot2)
library(purrr)


# Load phyloseq object
physeq_unrare <- readRDS("data/phyloseq_unrarefied.rds")

# Convert phyloseq object to a data frame of relative abundances
abun_df <- physeq_unrare %>%
  tax_glom(taxrank = "species") %>%
  microbiome::transform("compositional") %>%
  ps_melt() 

# Load list of guild species
guilds_df <- read.csv("data/taxa_guilds.csv") %>%
  dplyr::select(species, guild)

# Load ICB-associated taxa and format as an additional guild
icb_df <- read.csv("data/immunotherapy_bacteria_of_interest.csv") %>%
  transmute(species = Bacteria,
            guild = "ICB-associated")

# Combine guilds and ICB-associated taxa
guilds_df <- bind_rows(guilds_df, icb_df) %>%
  distinct()


# Wrangle and transform 
guilds_abun_df <- abun_df %>%
  filter(!is.na(timepoint_sub)) %>%
  mutate(timepoint_sub = factor(timepoint_sub,
                                levels = c("SCRN", "RI", "MOI", "EOI"))) %>%
  group_by(timepoint_sub, arm, species) %>%
  summarise(avg_abun = mean(Abundance), .groups = "drop") %>%
  filter(species %in% guilds_df$species) %>%
  left_join(guilds_df, by = "species", relationship = "many-to-many")


## Create plot ----

# Extract list of guilds
guilds <- unique(guilds_abun_df$guild) 

# Create separate plot for each guild
tax_guilds_comp_plots <- map(.x = guilds, 
                             ~{
                               
                               guilds_abun_df %>%
                                 filter(guild == .x) %>%
                                 ggplot(aes(x = timepoint_sub, y = avg_abun, fill = species)) +
                                 geom_bar(stat = "identity", position = "stack") +
                                 facet_wrap(~ arm) +  # Separate plots for each arm
                                 scale_fill_manual(values = c(RColorBrewer::brewer.pal(12, "Paired"),
                                                              RColorBrewer::brewer.pal(8, "Dark2"))) +
                                 scale_y_continuous(labels = scales::label_number(accuracy = 0.01)) +
                                 labs(x = "Timepoint", y = "Average relative abundance", fill = "species") +
                                 theme_classic(base_size = 10) +
                                 theme(legend.position = "bottom",
                                       legend.text = element_text(size = 6),
                                       legend.title = element_blank()) +
                                 ggtitle(.x)
                               
                             }) %>%
  set_names(guilds)

tax_guilds_comp_plots

# Save session info
writeLines(capture.output(sessionInfo()), "output/session_info/guilds_composition_sessionInfo.txt")


#Uncomment to save plots
# walk(.x = guilds,
#      ~ {
# 
#        # Extract plot
#        plot <- tax_guilds_comp_plots[[.x]]
# 
#        # Set file name for plot
#        plot_filename <- paste0(.x, "_guild_comp_plot.pdf")
# 
#        # Set file path
#        path <- paste0("output/figures/", plot_filename)
# 
#        # Save plot
#        ggsave(path,
#               plot,
#               dpi = 400,
#               height = 5,
#               width = 7.6)
# 
#      })
