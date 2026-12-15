###############################################################################
# QoL summary score trajectory (Fig. 3, panel b)
#
# Plots the mean ± SE of the QoL summary score by diet arm (Control vs Fiber)
# from screening to week 10, and annotates the Diet x week interaction
# p-value from a discrete-time linear mixed model.
#
# Input:  diet2_qol_satabdi.xlsx (one row per patient and week_number)
# Output: qol_descriptive_trajectory_output/plots/
#           qol_summary_score_mean_se.png and .pdf
#
# week_number coding:
#   0 = screening (SC), 1 = equilibration (RI),
#   2-11 = intervention weeks 1-10 (W1-W10),
#   12 = end of study (not analysed).
#
# Model:
#   qol_sum_score ~ Diet * week_f + (1 | acc_number), fit by REML.
#   Week is a factor (discrete time); p-values are Type III F tests with
#   Satterthwaite degrees of freedom. The p-value shown on the figure is the
#   Diet:week_f interaction.
#
# Visits with a missing summary score are excluded.
# Run from the quality_of_life folder (paths are relative).
###############################################################################

# ── 1. Packages ──────────────────────────────────────────────────────────────

suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(ggplot2)
  library(lmerTest)
})

# ── 2. Configuration ─────────────────────────────────────────────────────────

input_file <- "diet2_qol_satabdi.xlsx"
plot_dir   <- file.path("qol_descriptive_trajectory_output", "plots")
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

custom_colors <- c("Fiber" = "darkgreen", "Control" = "lightgreen")

# ── 3. Read and prepare data ─────────────────────────────────────────────────

# Arm labels: HFDI is reported as Fiber. Weeks 0-11 are kept (week 12 = end of
# study is excluded), and visits without a summary score are dropped.
df_plot <- read_excel(input_file) %>%
  filter(week_number %in% 0:11) %>%
  mutate(
    Diet = case_when(
      arm == "Control" ~ "Control",
      arm == "HFDI"    ~ "Fiber",
      TRUE             ~ NA_character_
    ),
    Diet       = factor(Diet, levels = c("Control", "Fiber")),
    acc_number = as.factor(acc_number),
    week_f     = factor(week_number)
  ) %>%
  filter(!is.na(Diet), !is.na(qol_sum_score))

# Mean ± SE per arm and week.
df_mean <- df_plot %>%
  group_by(Diet, week_number) %>%
  summarise(
    mean = mean(qol_sum_score, na.rm = TRUE),
    se   = sd(qol_sum_score, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  )

# ── 4. Discrete-time mixed model ─────────────────────────────────────────────

fit_f <- lmer(qol_sum_score ~ Diet * week_f + (1 | acc_number),
              data = df_plot, REML = TRUE)

# Type III ANOVA table (Diet, week_f, Diet:week_f).
a_f <- anova(fit_f, type = 3, ddf = "Satterthwaite")
print(a_f)

# Diet x week interaction p-value, shown on the figure.
p_int <- a_f["Diet:week_f", "Pr(>F)"]

# ── 5. Plot ──────────────────────────────────────────────────────────────────

p_sum_score <- ggplot(df_mean, aes(x = week_number, y = mean,
                                   colour = Diet, fill = Diet)) +
  geom_ribbon(aes(ymin = mean - se, ymax = mean + se),
              alpha = 0.15, linewidth = 0) +
  geom_line(linewidth = 1.2) +
  geom_point(size = 2) +
  scale_color_manual(values = custom_colors) +
  scale_fill_manual(values = custom_colors) +
  scale_x_continuous(breaks = 0:11,
                     labels = c("SC", "RI", paste0("W", 1:10))) +
  labs(x = "Week", y = "QOL Summary Score",
       title = "QOL Summary Score by Diet (mean ± SE)") +
  theme_bw() +
  annotate("text", x = -Inf, y = -Inf, hjust = -0.2, vjust = -1,
           label = sprintf("Diet × week interaction p = %.3f", p_int)) +
  ylim(0, 100)

print(p_sum_score)

# ── 6. Save ──────────────────────────────────────────────────────────────────

# ggsave(file.path(plot_dir, "qol_summary_score_mean_se.png"),
#        p_sum_score, width = 8, height = 6, units = "in", dpi = 300)
# ggsave(file.path(plot_dir, "qol_summary_score_mean_se.pdf"),
#        p_sum_score, width = 8, height = 6, units = "in")



# ── 7. Session info ──────────────────────────────────────────────────────────

# Records R and package versions used to produce the figure.
sink(file.path("qol_descriptive_trajectory_output", "sessionInfo.txt"))
print(sessionInfo())
sink()