###############################################################################
#  QoL descriptive trajectory plots
#  ---------------------------------------------------------------------------
#  Purpose
#    This script produces descriptive mean ± SE trajectory plots for EORTC/QoL
#    functional and symptom scales by diet arm.
#
#  Main outputs
#    1. Control — symptom trajectories
#    2. Control — functional trajectories
#    3. Fiber — symptom trajectories
#    4. Fiber — functional trajectories
#    5. Combined Control/Fiber — symptom trajectories
#    6. Combined Control/Fiber — functional trajectories
#    7. QOL summary score mean ± SE trajectory
#
#  Important
#    This is a descriptive plotting script. It does not fit mixed-effects models.
#    Inferential mixed-effects analyses are handled in:
#      QoL_02_mixed_effects_all_outcomes.R
#
#  Conservativeness of cleanup
#    The calculations and plot layers from the supplied QoL_analysis_cleaned.R
#    have been preserved. The only additions are comments, configurable paths,
#    output directories, ggsave() calls, and session-info export.
###############################################################################

# ── 0. User configuration ────────────────────────────────────────────────────

# Path to the QOL Excel file.
# Keep this as the same file used in the original analysis unless intentionally
# re-running on a different locked data extract.
input_file <- "diet2_qol_satabdi.xlsx"

# Output directory for descriptive plots and summary tables.
out_root <- "qol_descriptive_trajectory_output"
plot_dir <- file.path(out_root, "plots")
table_dir <- file.path(out_root, "tables")
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)

# Weeks to exclude from the functional/symptom plots.
# Original code excluded week 12.
exclude_weeks <- 12

# QOL variable groups.
# These definitions are shared with the mixed-effects script.
functional_vars <- c("qol_ql", "qol_pf", "qol_rf", "qol_ef", "qol_cf", "qol_sf")
symptom_vars    <- c("qol_fa", "qol_nv", "qol_pa", "qol_dy",
                     "qol_sl", "qol_ap", "qol_co", "qol_di", "qol_fi")

# Plot colours used in the original scripts.
arm_colors <- c("Control" = "lightgreen", "Fiber" = "darkgreen")
custom_colors <- c("Fiber" = "darkgreen", "Control" = "lightgreen")

# ── 1. Packages ──────────────────────────────────────────────────────────────

suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

# ── 2. Read and prepare data ─────────────────────────────────────────────────

# Required columns:
#   arm, acc_number, week_number,
#   functional_vars, symptom_vars, and qol_sum_score.
df <- read_excel(input_file)

# Harmonise the treatment-arm labels.
# The original code maps HFDI to Fiber and keeps Control as Control.
df <- df %>%
  mutate(
    Diet = case_when(
      arm == "Control" ~ "Control",
      arm == "HFDI"    ~ "Fiber",
      TRUE             ~ arm
    ),
    Diet = factor(Diet, levels = c("Control", "Fiber")),
    ID   = as.factor(acc_number)
  ) %>%
  filter(Diet %in% c("Control", "Fiber"))

# ── 3. Helper: compute population mean ± SE per week ─────────────────────────
#
# The original descriptive trajectory code uses a two-step summary:
#   1. Average each variable within Diet × week_number × subject.
#   2. Average those subject-level values across subjects by Diet × week × scale.
#
# This avoids giving extra weight to a subject if there are repeated rows for
# the same subject-week combination.

compute_mean_se <- function(data, vars, value_label = "Variable") {
  data %>%
    group_by(Diet, week_number, ID) %>%
    summarise(
      across(all_of(vars), ~ mean(.x, na.rm = TRUE)),
      .groups = "drop"
    ) %>%
    pivot_longer(
      cols      = all_of(vars),
      names_to  = value_label,
      values_to = "Score"
    ) %>%
    group_by(Diet, week_number, .data[[value_label]]) %>%
    summarise(
      Mean_Score = mean(Score, na.rm = TRUE),
      SE         = sd(Score, na.rm = TRUE) / sqrt(sum(!is.na(Score))),
      N          = sum(!is.na(Score)),
      .groups    = "drop"
    )
}

# ── 4. Compute summaries ─────────────────────────────────────────────────────

symptom_summary    <- compute_mean_se(df, symptom_vars,    "Symptom")
functional_summary <- compute_mean_se(df, functional_vars, "Functional")

# Save the descriptive summary tables used to create the plots.
# write.csv(symptom_summary,
#           file.path(table_dir, "qol_symptom_descriptive_summary.csv"),
#           row.names = FALSE)
# write.csv(functional_summary,
#           file.path(table_dir, "qol_functional_descriptive_summary.csv"),
#           row.names = FALSE)

# ── 5. Plot helpers ──────────────────────────────────────────────────────────

# Filter out excluded weeks.
filter_weeks <- function(data) {
  if (!is.null(exclude_weeks)) {
    filter(data, !week_number %in% exclude_weeks)
  } else {
    data
  }
}

# Single-arm plot.
# This preserves the original plot structure:
#   line + point + error bar, faceted by symptom/functional scale.
plot_single_arm <- function(data, facet_var, colour, title, y_lab) {
  ggplot(filter_weeks(data), aes(x = week_number, y = Mean_Score)) +
    geom_line(aes(group = 1), linewidth = 1, colour = colour) +
    geom_point(size = 2, colour = colour) +
    geom_errorbar(aes(ymin = Mean_Score - SE, ymax = Mean_Score + SE),
                  width = 0.2, alpha = 0.7, colour = colour) +
    facet_wrap(as.formula(paste("~", facet_var))) +
    theme_minimal() +
    labs(title = title, x = "Week number", y = y_lab) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
}

# Combined-arm plot.
# This preserves the original plot structure:
#   SE ribbon + line + point, faceted by symptom/functional scale.
plot_combined <- function(data, facet_var, title, y_lab) {
  ggplot(filter_weeks(data),
         aes(x = week_number, y = Mean_Score, colour = Diet, fill = Diet)) +
    geom_ribbon(aes(ymin = Mean_Score - SE,
                    ymax = Mean_Score + SE,
                    group = Diet),
                alpha = 0.15, linewidth = 0) +
    geom_line(aes(group = Diet), linewidth = 1) +
    geom_point(size = 2) +
    scale_colour_manual(values = arm_colors) +
    scale_fill_manual(values = arm_colors) +
    facet_wrap(as.formula(paste("~", facet_var))) +
    theme_minimal() +
    labs(title = title, x = "Week number", y = y_lab) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
}

# Save helper. Saving does not alter the plotted object; it only writes it to disk.
save_plot_png_pdf <- function(plot_object, file_stub, width = 10, height = 7) {
  ggsave(file.path(plot_dir, paste0(file_stub, ".png")),
         plot_object, width = width, height = height, units = "in", dpi = 300)
  ggsave(file.path(plot_dir, paste0(file_stub, ".pdf")),
         plot_object, width = width, height = height, units = "in")
}

# ── 6. Generate and save functional/symptom plots ────────────────────────────

# 6a. Control — Symptoms
p_ctrl_sym <- plot_single_arm(
  symptom_summary %>% filter(Diet == "Control"),
  "Symptom", arm_colors["Control"],
  "Control (20 g/d) — Symptom trajectories",
  "Mean symptom score"
)
print(p_ctrl_sym)
# save_plot_png_pdf(p_ctrl_sym, "control_symptom_trajectories")

# 6b. Control — Functional
p_ctrl_fun <- plot_single_arm(
  functional_summary %>% filter(Diet == "Control"),
  "Functional", arm_colors["Control"],
  "Control (20 g/d) — Functional trajectories",
  "Mean functional score"
)
print(p_ctrl_fun)
# save_plot_png_pdf(p_ctrl_fun, "control_functional_trajectories")

# 6c. Fiber — Symptoms
p_fib_sym <- plot_single_arm(
  symptom_summary %>% filter(Diet == "Fiber"),
  "Symptom", arm_colors["Fiber"],
  "High fiber (30–50 g/d) — Symptom trajectories",
  "Mean symptom score"
)
print(p_fib_sym)
#save_plot_png_pdf(p_fib_sym, "fiber_symptom_trajectories")

# 6d. Fiber — Functional
p_fib_fun <- plot_single_arm(
  functional_summary %>% filter(Diet == "Fiber"),
  "Functional", arm_colors["Fiber"],
  "High fiber (30–50 g/d) — Functional trajectories",
  "Mean functional score"
)
print(p_fib_fun)
#save_plot_png_pdf(p_fib_fun, "fiber_functional_trajectories")

# 6e. Combined — Symptoms
p_comb_sym <- plot_combined(
  symptom_summary,
  "Symptom",
  "Control vs High Fiber — Symptom trajectories",
  "Mean symptom score"
)
print(p_comb_sym)
#save_plot_png_pdf(p_comb_sym, "combined_symptom_trajectories")

# 6f. Combined — Functional
p_comb_fun <- plot_combined(
  functional_summary,
  "Functional",
  "Control vs High Fiber — Functional trajectories",
  "Mean functional score"
)
print(p_comb_fun)
#save_plot_png_pdf(p_comb_fun, "combined_functional_trajectories")

# ── 7. Descriptive QOL summary-score plot ────────────────────────────────────
#
# This block is preserved from the supplied script. Note that unlike the
# functional/symptom plots above, this summary-score plot computes the Diet × week
# mean directly from df_plot rather than first averaging within subject-week.
# This does not matter if there is at most one row per subject-week; otherwise it
# can give repeated records extra weight. It is intentionally left unchanged to
# preserve the submitted plot and numerical summaries.

df_plot <- df %>%
  filter(week_number %in% 0:11) %>%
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

# Mean ± SE per Diet × week.
df_mean <- df_plot %>%
  group_by(Diet, week_number) %>%
  summarise(
    mean = mean(qol_sum_score, na.rm = TRUE),
    se   = sd(qol_sum_score, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  )

# write.csv(df_mean,
#           file.path(table_dir, "qol_summary_score_descriptive_summary.csv"),
#           row.names = FALSE)

p_sum_score <- ggplot(df_mean, aes(x = week_number, y = mean,
                                   colour = Diet, fill = Diet)) +
  geom_ribbon(aes(ymin = mean - se, ymax = mean + se),
              alpha = 0.15, linewidth = 0) +
  geom_line(linewidth = 1.2) +
  geom_point(size = 2) +
  scale_color_manual(values = custom_colors) +
  scale_fill_manual(values = custom_colors) +
  scale_x_continuous(breaks = 0:11,
                     labels = function(x) ifelse(x == 0, "BL", paste0("W", x))) +
  labs(x = "Week", y = "QOL Summary Score",
       title = "QOL Summary Score by Diet (mean ± SE)") +
  theme_bw()

print(p_sum_score)
# save_plot_png_pdf(p_sum_score, "qol_summary_score_mean_se", width = 8, height = 6)

# ── 8. Reproducibility record ────────────────────────────────────────────────

# sink(file.path(out_root, "sessionInfo.txt"))
# print(sessionInfo())
# sink()

cat("\nDone.\n")
cat("Plots saved to: ", plot_dir, "\n")
cat("Tables saved to:", table_dir, "\n")

