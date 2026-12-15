###############################################################################
#  QOL summary score — mixed-effects model, random intercept only
#  ---------------------------------------------------------------------------
#  Purpose
#    Fit the original summary-score-only mixed-effects model:
#
#      qol_sum_score ~ Diet * week_number + (1 | acc_number)
#
#  Important overlap warning
#    This script duplicates the qol_sum_score portion of:
#      QoL_02_mixed_effects_all_outcomes.R
#
#    The difference is that this script always uses a random-intercept-only
#    model, whereas the all-outcomes script attempts a random-slope model and
#    may use it if the model is non-singular and improves fit by LRT.
#
#    Therefore, if both scripts are submitted and both are used for inference,
#    the qol_sum_score p-values and predicted trajectories may not match.
#    For a clean submission, use this file only if the manuscript specifically
#    reports the random-intercept-only summary-score model.
#
###############################################################################

# ── 0. User configuration ────────────────────────────────────────────────────

# Optional standalone input file.
input_file <- "~/Documents/Diet2.0/diet2_qol_satabdi.xlsx"

out_root <- "~/Documents/Diet2.0/qol_sum_score_lmm_output"
plot_dir <- file.path(out_root, "plots")
table_dir <- file.path(out_root, "tables")
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)

custom_colors <- c("Fiber" = "darkgreen", "Control" = "lightgreen")

# ── 1. Packages ──────────────────────────────────────────────────────────────

suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(ggplot2)
  library(lme4)
  library(lmerTest)
  library(emmeans)
})

# ── 2. Data ──────────────────────────────────────────────────────────────────

if (!exists("df")) {
  df <- read_excel(input_file)
}

df_raw <- df

# ── 3. Clean data ────────────────────────────────────────────────────────────

df_clean <- df_raw %>%
  filter(week_number != 12) %>%
  mutate(
    Diet = case_when(
      arm == "Control" ~ "Control",
      arm == "HFDI"    ~ "Fiber",
      TRUE             ~ NA_character_
    ),
    Diet       = factor(Diet, levels = c("Control", "Fiber")),
    acc_number = as.factor(acc_number)
  ) %>%
  filter(!is.na(Diet), !is.na(qol_sum_score))

wk_all <- sort(unique(df_clean$week_number))
week_labels <- function(x) paste0("W", x)

# ── 4. Sample sizes ──────────────────────────────────────────────────────────

counts <- df_clean %>%
  group_by(Diet, week_number) %>%
  summarise(n_obs = n(),
            n_patients = n_distinct(acc_number),
            .groups = "drop") %>%
  arrange(week_number, Diet)

cat("=== Sample sizes ===\n")
print(counts)

write.csv(counts,
          file.path(table_dir, "qol_sum_score_sample_sizes.csv"),
          row.names = FALSE)

# ── 5. Fit random-intercept-only model ───────────────────────────────────────

fit <- lmerTest::lmer(
  qol_sum_score ~ Diet * week_number + (1 | acc_number),
  data = df_clean, REML = FALSE
)

cat("\n=== Model summary ===\n")
print(summary(fit))

# ICC from fitted random-intercept model.
vc  <- as.data.frame(VarCorr(fit))
icc <- vc$vcov[vc$grp == "acc_number"] / sum(vc$vcov)
cat(sprintf("\nICC (acc_number) = %.3f\n", icc))

# ── 6. Type-III F-tests ──────────────────────────────────────────────────────

type3_anova <- anova(fit, type = 3, ddf = "Satterthwaite")

cat("\n=== Type-III ANOVA ===\n")
print(type3_anova)

# ── 7. LRT for Diet × week_number interaction ────────────────────────────────

fit_noint <- lmerTest::lmer(
  qol_sum_score ~ Diet + week_number + (1 | acc_number),
  data = df_clean, REML = FALSE
)

lrt_interaction <- anova(fit_noint, fit)

cat("\n=== LRT: Diet × week_number interaction ===\n")
print(lrt_interaction)

# ── 8. EMMs and pairwise diet contrasts at each week ─────────────────────────

emm <- emmeans(fit, ~ Diet | week_number, at = list(week_number = wk_all))

cat("\n=== EMMs: Diet at each week ===\n")
emm_summary <- summary(emm)
print(emm_summary)

cat("\n=== Pairwise Diet contrasts at each week ===\n")
emm_pairs <- pairs(emm, adjust = "none")
emm_pairs_summary <- summary(emm_pairs)
print(emm_pairs_summary)

# ── 9. Estimated slopes by Diet ──────────────────────────────────────────────

emt <- emtrends(fit, ~ Diet, var = "week_number")

cat("\n=== Estimated slopes (change per week) by Diet ===\n")
emt_summary <- summary(emt)
print(emt_summary)

cat("\n=== Contrast of slopes (Fiber − Control) ===\n")
emt_pairs <- pairs(emt, adjust = "none")
emt_pairs_summary <- summary(emt_pairs)
print(emt_pairs_summary)

# # Save model tables.
# write.csv(as.data.frame(type3_anova),
#           file.path(table_dir, "qol_sum_score_type3_anova.csv"))
# write.csv(as.data.frame(lrt_interaction),
#           file.path(table_dir, "qol_sum_score_interaction_lrt.csv"))
# write.csv(as.data.frame(emm_summary),
#           file.path(table_dir, "qol_sum_score_emmeans_by_week.csv"),
#           row.names = FALSE)
# write.csv(as.data.frame(emm_pairs_summary),
#           file.path(table_dir, "qol_sum_score_weekly_diet_contrasts.csv"),
#           row.names = FALSE)
# write.csv(as.data.frame(emt_summary),
#           file.path(table_dir, "qol_sum_score_slopes_by_diet.csv"),
#           row.names = FALSE)
# write.csv(as.data.frame(emt_pairs_summary),
#           file.path(table_dir, "qol_sum_score_slope_contrast.csv"),
#           row.names = FALSE)

# ── 10. Plot: predicted trajectories + raw data ──────────────────────────────
#
# This preserves the original model-based plot:
#   fitted EMM trajectory + confidence ribbon,
#   raw subject trajectories,
#   raw points,
#   original colors, labels, and theme.

emm_fine <- emmeans(
  fit, ~ Diet | week_number,
  at = list(week_number = seq(min(wk_all), max(wk_all), length.out = 50))
)

plot_df <- as.data.frame(emm_fine) %>%
  mutate(week_number = as.numeric(as.character(week_number)))

p <- ggplot(plot_df, aes(x = week_number, y = emmean, colour = Diet, fill = Diet)) +
  geom_ribbon(aes(ymin = lower.CL, ymax = upper.CL), alpha = 0.15, linewidth = 0) +
  geom_line(linewidth = 1.2) +
  geom_line(data = df_clean,
            aes(x = week_number, y = qol_sum_score, group = acc_number),
            alpha = 0.15, inherit.aes = FALSE) +
  geom_point(data = df_clean,
             aes(x = week_number, y = qol_sum_score, colour = Diet),
             alpha = 0.25, size = 1, inherit.aes = FALSE) +
  scale_color_manual(values = custom_colors) +
  scale_fill_manual(values = custom_colors) +
  scale_x_continuous(breaks = wk_all, labels = week_labels) +
  labs(x = "Week", y = "QOL Summary Score",
       title = "qol_sum_score — LMM: Diet × continuous time") +
  theme_bw()

print(p)

# ggsave(file.path(plot_dir, "qol_sum_score_lmm_traj.png"),
#        p, width = 10, height = 7, units = "in", dpi = 300)
# ggsave(file.path(plot_dir, "qol_sum_score_lmm_traj.pdf"),
#        p, width = 10, height = 7, units = "in")

# ── 11. Diagnostics ──────────────────────────────────────────────────────────

p_d1 <- ggplot(data.frame(fitted = fitted(fit), resid = residuals(fit)),
               aes(x = fitted, y = resid)) +
  geom_point(alpha = 0.4) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "red") +
  geom_smooth(method = "loess", se = FALSE, colour = "blue", linewidth = 0.8) +
  labs(x = "Fitted", y = "Residuals", title = "Residuals vs Fitted") +
  theme_bw()
print(p_d1)

# ggsave(file.path(plot_dir, "qol_sum_score_resid_fitted.png"),
#        p_d1, width = 8, height = 6, units = "in", dpi = 300)
# ggsave(file.path(plot_dir, "qol_sum_score_resid_fitted.pdf"),
#        p_d1, width = 8, height = 6, units = "in")

p_d2 <- ggplot(data.frame(r = residuals(fit)), aes(sample = r)) +
  stat_qq(alpha = 0.4) +
  stat_qq_line(colour = "red") +
  labs(title = "QQ plot of residuals") +
  theme_bw()
print(p_d2)

# ggsave(file.path(plot_dir, "qol_sum_score_qq_residuals.png"),
#        p_d2, width = 8, height = 6, units = "in", dpi = 300)
# ggsave(file.path(plot_dir, "qol_sum_score_qq_residuals.pdf"),
#        p_d2, width = 8, height = 6, units = "in")

p_d3 <- ggplot(data.frame(intercept = ranef(fit)$acc_number[, 1]),
               aes(sample = intercept)) +
  stat_qq(alpha = 0.4) +
  stat_qq_line(colour = "red") +
  labs(title = "QQ plot of random intercepts (acc_number)") +
  theme_bw()
print(p_d3)

# ggsave(file.path(plot_dir, "qol_sum_score_qq_random_intercepts.png"),
#        p_d3, width = 8, height = 6, units = "in", dpi = 300)
# ggsave(file.path(plot_dir, "qol_sum_score_qq_random_intercepts.pdf"),
#        p_d3, width = 8, height = 6, units = "in")

# ── 12. Reproducibility record ───────────────────────────────────────────────

sink(file.path(out_root, "sessionInfo.txt"))
print(sessionInfo())
sink()

cat("\nDone.\n")
cat("Plots saved to: ", plot_dir, "\n")
cat("Tables saved to:", table_dir, "\n")
