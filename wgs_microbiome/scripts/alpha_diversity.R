library(dplyr)
library(phyloseq)
library(lme4)
library(car)
library(emmeans)
library(tidyr)
library(ggplot2)
library(ggpubr)
library(tibble)
# Load rarefied phyloseq object ----
physeq <- readRDS("data/phyloseq_rarefied.rds")

metadata <- physeq %>%
  sample_data() %>%
  data.frame()

# Calculate alpha diversity ----
a1 <- estimate_richness(physeq) %>%
  rownames_to_column("sample") %>%
  rename(Richness = "Observed")

# Add metadata; drop rows missing InvSimpson/timepoint_sub so patient lines
# stay continuous across missing samples
alpha_tp <- metadata %>%
  right_join(a1, by = "sample") %>%
  drop_na(InvSimpson, timepoint_sub)

tp_levels <- levels(alpha_tp$timepoint_sub)
arm_levels <- levels(factor(alpha_tp$arm))

# Model ----
alpha_lm_tp <- lmer(InvSimpson ~ arm * timepoint_sub + (1 | patient), data = alpha_tp)

alpha_anova_tp <- Anova(alpha_lm_tp, type = 3) %>%
  data.frame() %>%
  rename(p_value = `Pr..Chisq.`) %>%
  mutate(Chisq = round(Chisq, digits = 2),
         p_value = ifelse(p_value < 0.0001, "<0.0001", round(p_value, digits = 4)))

alpha_anova_tp

# Estimated marginal means and SEs
alpha_emm_tp <- emmeans(alpha_lm_tp, ~ arm * timepoint_sub) %>%
  data.frame()

# Extract pairwise comparisons between SCRN and EOI within each arm

  alpha_pairs_tp <- emmeans(alpha_lm_tp, ~ timepoint_sub | arm,
                            at = list(timepoint_sub = c("SCRN", "EOI"))) %>%
  pairs(reverse = TRUE) %>%                      
  summary(by = NULL, adjust = "fdr") %>%       
  data.frame() %>%
  mutate(across(c(estimate, SE, df, t.ratio), ~ round(.x, 2)),
         p_label = ifelse(p.value < 0.0001, "<0.0001", round(p.value, 4)))

alpha_pairs_tp
# Numeric x positions with a small offset by arm so the arms don't overlap
# (same offset used for points, patient lines, and means)
offset <- setNames(c(-0.12, 0.12), arm_levels)

alpha_tp <- alpha_tp %>%
  mutate(x_num = as.integer(timepoint_sub) + offset[as.character(arm)])

alpha_emm_tp <- alpha_emm_tp %>%
  mutate(x_num = as.integer(timepoint_sub) + offset[as.character(arm)])

# Palette ----
arm_pal <- c("Control" = '#a3c14a',
             "High fiber" = '#2c5e2e')

# Plot ----
alpha_plot_tp <- ggplot(alpha_emm_tp, aes(x = x_num, y = emmean, color = arm, fill = arm)) +
  geom_line(aes(y = InvSimpson, group = patient), alpha = 0.2, data = alpha_tp, show.legend = FALSE) +
  geom_jitter(aes(y = InvSimpson), alpha = 0.6, data = alpha_tp, size = 0.7, width = 0.03) +
  geom_line(aes(group = arm), linewidth = 1, show.legend = FALSE) +
  geom_linerange(aes(ymin = emmean - SE, ymax = emmean + SE), linewidth = 0.4, show.legend = FALSE) +
  geom_point(size = 3) +
  theme_classic() +
  scale_color_manual(values = arm_pal) +
  scale_fill_manual(values = arm_pal) +
  scale_x_continuous(breaks = seq_along(tp_levels), labels = tp_levels) +
  labs(y = "Taxonomic InvSimpson",
       x = "Timepoint")

alpha_plot_tp

# Save plot with anova table ----
alpha_anova_plot_tp <- ggarrange(alpha_plot_tp,
                                 ggtexttable(alpha_anova_tp %>% data.frame()),
                                 ncol = 1,
                                 heights = c(4, 1))

alpha_anova_plot_tp

writeLines(capture.output(sessionInfo()), "output/session_info/alpha_diversity_sessionInfo.txt")
# Uncomment to save plot
# ggsave("output/figures/alpha_diversity/alpha_timepoint_sub.pdf",
#        alpha_anova_plot_tp,
#        height = 6,
#        width = 6.5)