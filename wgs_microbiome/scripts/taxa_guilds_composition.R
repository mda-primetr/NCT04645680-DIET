library(phyloseq)
library(dplyr)
library(microViz)
library(ggplot2)
library(purrr)
library(lme4)
library(car)
library(ggpubr)


# Load phyloseq object
physeq_unrare <- readRDS("data/phyloseq_unrarefied.rds")

# Convert phyloseq object to a data frame of relative abundances
abun_df <- physeq_unrare %>%
  tax_glom(taxrank = "species") %>%
  microbiome::transform("compositional") %>%
  ps_melt()

# Load revised guild species list (includes the ICB guild) and keep included species
guilds_df <- read.csv("data/taxa_guilds_revised.csv") %>%
  filter(include) %>%
  distinct(species, guild)

# Check for guild species with no exact name match in the phyloseq object
guilds_df %>%
  filter(!species %in% abun_df$species)


# Wrangle and transform
abun_tp_df <- abun_df %>%
  filter(!is.na(timepoint_sub)) %>%
  mutate(timepoint_sub = factor(timepoint_sub,
                                levels = c("SCRN", "RI", "MOI", "EOI")),
         arm = factor(arm))

# Average species abundances (for plotting)
guilds_abun_df <- abun_tp_df %>%
  group_by(timepoint_sub, arm, species) %>%
  summarise(avg_abun = mean(Abundance), .groups = "drop") %>%
  filter(species %in% guilds_df$species) %>%
  left_join(guilds_df, by = "species", relationship = "many-to-many")

# Cumulative guild abundance within each sample (for models)
sample_guild_df <- abun_tp_df %>%
  filter(species %in% guilds_df$species) %>%
  left_join(guilds_df, by = "species", relationship = "many-to-many") %>%
  group_by(Sample, patient, arm, timepoint_sub, guild) %>%
  summarise(cum_abun = sum(Abundance), .groups = "drop")

# Logit transform, with a pseudocount for absent guilds
pc <- min(sample_guild_df$cum_abun[sample_guild_df$cum_abun > 0]) / 2

sample_guild_df <- sample_guild_df %>%
  mutate(logit_abun = qlogis(pmin(pmax(cum_abun, pc), 1 - pc)))


## Models ----

# Extract list of guilds
guilds <- unique(guilds_abun_df$guild)

# One mixed model and Type III ANOVA table per guild
guild_anovas <- map(.x = guilds,
                    ~{
                      
                      mod <- lmer(logit_abun ~ arm * timepoint_sub + (1 | patient),
                                  data = filter(sample_guild_df, guild == .x),
                                  contrasts = list(arm = "contr.sum",
                                                   timepoint_sub = "contr.sum"))
                      
                      Anova(mod, type = 3) %>%
                        data.frame() %>%
                        rename(p_value = `Pr..Chisq.`)
                      
                    }) %>%
  set_names(guilds)

# Interaction p-values, BH-adjusted across guilds
interaction_res <- data.frame(
  guild = guilds,
  p_value = map_dbl(guild_anovas, ~ .x["arm:timepoint_sub", "p_value"])
) %>%
  mutate(q_value = p.adjust(p_value, method = "BH"))

interaction_res

# Format tables for display
guild_anovas <- map(guild_anovas,
                    ~ .x %>%
                      mutate(Chisq = round(Chisq, digits = 2),
                             p_value = ifelse(p_value < 0.0001, "<0.0001",
                                              round(p_value, digits = 4))))


## Create plot ----

# Create separate plot for each guild, with ANOVA table below
tax_guilds_comp_plots <- map(.x = guilds,
                             ~{
                               
                               comp_plot <- guilds_abun_df %>%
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
                               
                               ggarrange(comp_plot,
                                         ggtexttable(guild_anovas[[.x]],
                                                     theme = ttheme(base_size = 9)),
                                         ncol = 1,
                                         heights = c(4, 1))
                               
                             }) %>%
  set_names(guilds)

tax_guilds_comp_plots

# Save session info
writeLines(capture.output(sessionInfo()), "output/session_info/guilds_composition_sessionInfo.txt")


#Uncomment to save plots
walk(.x = guilds,
     ~ {

       # Extract plot
       plot <- tax_guilds_comp_plots[[.x]]

       # Set file name for plot
       plot_filename <- paste0(.x, "_guild_comp_plot.pdf")

       # Set file path
       path <- paste0("output/figures/", plot_filename)

       # Save plot
       ggsave(path,
              plot,
              dpi = 400,
              height = 6.5,
              width = 7.6)

     })
