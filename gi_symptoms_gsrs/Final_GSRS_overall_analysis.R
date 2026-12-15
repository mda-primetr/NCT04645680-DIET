################################################################################
# GSRS_overall_analysis_plot_preserved.R
#
# Purpose:
#   Cleaned submission script for the overall GSRS-IBS score analysis.
#
# Main analysis:
#   1. Compute patient-level overall GSRS-IBS score by summing symptom scores at
#      each timepoint for each participant.
#   2. Summarize mean overall GSRS-IBS score by treatment arm and timepoint.
#   3. Add bootstrap 95% confidence intervals for the arm/timepoint means.
#   4. Generate the same two trajectory plots as the original script:
#        a) all timepoints: Baseline, EQU, Week1-Week9, EOI
#        b) ramp-up period only: EQU, Week1-Week9
#   5. Fit mixed-effects models for the overall trajectory.
#
# Usage:
#   Rscript GSRS_overall_analysis_plot_preserved.R \
#     "DIET 2.0 GSRS EOI updated to weeks.xlsx" \
#     "GSRS_outputs"
#
# If command-line arguments are omitted, edit input_file and output_dir below.
################################################################################

rm(list = ls())

suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(tidyr)
  library(lme4)
  library(lmerTest)
  library(ggplot2)
})

# -----------------------------------------------------------------------------
# User settings
# -----------------------------------------------------------------------------

args <- commandArgs(trailingOnly = TRUE)

input_file <- if (length(args) >= 1) {
  args[[1]]
} else {
  "DIET 2.0 GSRS EOI updated to weeks.xlsx"
}

output_dir <- if (length(args) >= 2) {
  args[[2]]
} else {
  "GSRS_outputs"
}

set.seed(2026)
n_boot <- 1000

if (!file.exists(input_file)) {
  stop(
    "Input file not found: ", input_file,
    "\nProvide the Excel file path as the first command-line argument or edit input_file."
  )
}

if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
}

levels_time <- c(
  "Baseline", "EQU", "Week1", "Week2", "Week3", "Week4",
  "Week5", "Week6", "Week7", "Week8", "Week9", "EOI"
)

levels_no_base_no_eoi <- c(
  "EQU", "Week1", "Week2", "Week3", "Week4",
  "Week5", "Week6", "Week7", "Week8", "Week9"
)

# -----------------------------------------------------------------------------
# Helper functions
# -----------------------------------------------------------------------------

standardize_column_name <- function(x) {
  x0 <- trimws(x)
  x0 <- gsub("\\s+", " ", x0)

  if (grepl("^arm$", x0, ignore.case = TRUE)) return("Arm")
  if (grepl("^symptoms?$", x0, ignore.case = TRUE)) return("Symptoms")
  if (grepl("^onstudy[ ._]*id$", x0, ignore.case = TRUE)) return("Onstudy.ID")

  if (grepl("^baseline$", x0, ignore.case = TRUE)) return("Baseline")
  if (grepl("^equ$", x0, ignore.case = TRUE)) return("EQU")
  if (grepl("^eoi$", x0, ignore.case = TRUE)) return("EOI")
  if (grepl("^week[ ._]*[0-9]+$", x0, ignore.case = TRUE)) {
    week_num <- sub("^week[ ._]*([0-9]+)$", "\\1", x0, ignore.case = TRUE)
    return(paste0("Week", week_num))
  }

  x0
}

as_numeric_clean <- function(x) {
  suppressWarnings(as.numeric(as.character(x)))
}

# Symptom scores are summed with na.rm = TRUE. Therefore, if all symptom items are missing for a participant
# at a timepoint, the resulting sum is 0, as in sum(x, na.rm = TRUE).


# sum_original_style <- function(x) {
#   sum(as_numeric_clean(x), na.rm = TRUE)
# }


sum_original_style <- function(x) {
  x <- as_numeric_clean(x)
  if (all(is.na(x))) return(NA_real_)   # no visit recorded: keep as missing, not 0
  sum(x, na.rm = TRUE)
}
mean_original_style <- function(x) {
  mean(as_numeric_clean(x), na.rm = TRUE)
}

sd_original_style <- function(x) {
  sd(as_numeric_clean(x), na.rm = TRUE)
}

bootstrap_ci <- function(x, n_boot = 1000, ci = 0.95) {
  x <- as_numeric_clean(x)
  x <- x[!is.na(x)]

  if (length(x) == 0) {
    return(c(CI_low = NA_real_, CI_high = NA_real_))
  }

  boot_means <- replicate(n_boot, mean(sample(x, replace = TRUE), na.rm = TRUE))
  alpha <- (1 - ci) / 2

  c(
    CI_low = as.numeric(quantile(boot_means, probs = alpha, names = FALSE)),
    CI_high = as.numeric(quantile(boot_means, probs = 1 - alpha, names = FALSE))
  )
}

save_model_summary <- function(model, file_path) {
  capture.output(
    {
      print(summary(model))
      cat("\n\nType III ANOVA table:\n")
      print(anova(model, type = 3))
    },
    file = file_path
  )
}

# -----------------------------------------------------------------------------
# Read and standardize data
# -----------------------------------------------------------------------------

raw_data <- readxl::read_excel(input_file)
names(raw_data) <- make.unique(vapply(names(raw_data), standardize_column_name, character(1)))

required_cols <- c("Arm", "Onstudy.ID")
missing_required <- setdiff(required_cols, names(raw_data))
if (length(missing_required) > 0) {
  stop(
    "The input file is missing required columns: ",
    paste(missing_required, collapse = ", "),
    "\nExpected columns include Arm, Onstudy.ID, and GSRS timepoint columns."
  )
}

time_cols <- intersect(levels_time, names(raw_data))
missing_time <- setdiff(levels_time, time_cols)
if (length(missing_time) > 0) {
  warning(
    "The following expected timepoint columns were not found and will be omitted: ",
    paste(missing_time, collapse = ", ")
  )
}

if (length(time_cols) == 0) {
  stop("No GSRS timepoint columns were found after standardizing column names.")
}

analysis_data <- raw_data %>%
  mutate(
    Arm_clean = toupper(trimws(as.character(Arm))),
    Group = case_when(
      Arm_clean == "C" ~ "Control",
      Arm_clean == "F" ~ "Fiber",
      TRUE ~ NA_character_
    ),
    Onstudy.ID = as.factor(Onstudy.ID)
  ) %>%
  filter(!is.na(Group)) %>%
  mutate(across(all_of(time_cols), as_numeric_clean))

# -----------------------------------------------------------------------------
# Create patient-level overall GSRS-IBS scores
# -----------------------------------------------------------------------------

# For each participant, sum each timepoint across symptom rows to form the overall GSRS-IBS score.
summary_stats_studyID <- analysis_data %>%
  group_by(Onstudy.ID, Group) %>%
  summarise(
    across(
      all_of(time_cols),
      list(
        sum = sum_original_style,
        mean = mean_original_style,
        sd = sd_original_style
      ),
      .names = "{.col}_{.fn}"
    ),
    .groups = "drop"
  )

combined_summary_long <- summary_stats_studyID %>%
  select(Onstudy.ID, Group, matches("^(Baseline|EQU|Week[0-9]+|EOI)_(sum|mean|sd)$")) %>%
  pivot_longer(
    cols = -c(Onstudy.ID, Group),
    names_to = c("Time", ".value"),
    names_pattern = "^(Baseline|EQU|Week[0-9]+|EOI)_(sum|mean|sd)$"
  ) %>%
  mutate(
    Time = factor(Time, levels = levels_time),
    Group = factor(Group, levels = c("Control", "Fiber")),
    Time_num = as.integer(Time) - 1L
  ) %>%
  arrange(Group, Onstudy.ID, Time)

write.csv(
  combined_summary_long,
  file = file.path(output_dir, "GSRS_patient_level_overall_scores.csv"),
  row.names = FALSE
)

# -----------------------------------------------------------------------------
# Summary statistics and bootstrap confidence intervals
# -----------------------------------------------------------------------------

combined_summary_long_mean <- combined_summary_long %>%
  group_by(Time, Group) %>%
  summarise(
    sum_score = sum(sum, na.rm = TRUE),
    Mean_Score = mean(sum, na.rm = TRUE),
    SE = sd(sum, na.rm = TRUE) / sqrt(sum(!is.na(sum))),
    SE_sum = sd(sum, na.rm = TRUE) * sqrt(sum(!is.na(sum))),
    .groups = "drop"
  ) %>%
  mutate(Time = factor(Time, levels = levels_time))

write.csv(
  combined_summary_long_mean,
  file = file.path(output_dir, "GSRS_arm_time_summary_standard_error.csv"),
  row.names = FALSE
)

boot_results <- combined_summary_long %>%
  group_by(Time, Group) %>%
  summarise(
    sum_score = sum(sum, na.rm = TRUE),
    Mean_Score = mean(sum, na.rm = TRUE),
    CI_low = bootstrap_ci(sum, n_boot = n_boot)[1],
    CI_high = bootstrap_ci(sum, n_boot = n_boot)[2],
    .groups = "drop"
  ) %>%
  mutate(Time = factor(Time, levels = levels_time))

write.csv(
  boot_results,
  file = file.path(output_dir, "GSRS_arm_time_summary_bootstrap_CI.csv"),
  row.names = FALSE
)

# -----------------------------------------------------------------------------
# Plots
# -----------------------------------------------------------------------------

# Plot with bootstrap CIs for overall GSRS score: all timepoints.
p_all <- ggplot(boot_results, aes(x = Time, y = Mean_Score, color = Group, group = Group)) +
  geom_line(size = 1.2) +
  geom_point(size = 3) +
  geom_ribbon(aes(ymin = CI_low, ymax = CI_high, fill = Group),
              alpha = 0.2, linetype = "blank") +
  scale_fill_manual(values = c("Fiber" = "darkgreen", "Control" = "lightgreen")) +
  scale_color_manual(values = c("Fiber" = "darkgreen", "Control" = "lightgreen")) +
  theme_minimal() +
  labs(
    title = "",
    x = "",
    y = "Mean GSRS-IBS Score"
  ) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1)
  ) +
  ylim(0, 18)

# no-Baseline/no-EOI plot.
boot_results_nb <- combined_summary_long %>%
  dplyr::filter(!(Time %in% c("Baseline", "EOI"))) %>%
  droplevels() %>%
  dplyr::mutate(Time = factor(Time, levels = levels_no_base_no_eoi)) %>%
  dplyr::group_by(Time, Group) %>%
  dplyr::summarise(
    sum_score  = sum(sum, na.rm = TRUE),
    Mean_Score = mean(sum, na.rm = TRUE),
    CI_low     = bootstrap_ci(sum, n_boot = n_boot)[1],
    CI_high    = bootstrap_ci(sum, n_boot = n_boot)[2],
    .groups    = "drop"
  )

write.csv(
  boot_results_nb,
  file = file.path(output_dir, "GSRS_arm_time_summary_rampup_only_bootstrap_CI.csv"),
  row.names = FALSE
)

# Plot with bootstrap CIs for ramp-up period only: EQU through Week9.
p_rampup <- ggplot(boot_results_nb, aes(x = Time, y = Mean_Score, color = Group, group = Group)) +
  geom_line(size = 1.2) +
  geom_point(size = 3) +
  geom_ribbon(aes(ymin = CI_low, ymax = CI_high, fill = Group),
              alpha = 0.2, linetype = "blank") +
  scale_fill_manual(values = c("Fiber" = "darkgreen", "Control" = "lightgreen")) +
  scale_color_manual(values = c("Fiber" = "darkgreen", "Control" = "lightgreen")) +
  theme_minimal() +
  labs(x = "", y = "Mean GSRS-IBS Score") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

# Print plots when running interactively.
print(p_all)
print(p_rampup)

# Save plots for submission.
ggsave(
  filename = file.path(output_dir, "Supplementary_Figure_S4E_Overall_GSRS_all_timepoints.pdf"),
  plot = p_all,
  width = 7,
  height = 5
)

ggsave(
  filename = file.path(output_dir, "Supplementary_Figure_S4E_Overall_GSRS_all_timepoints.png"),
  plot = p_all,
  width = 7,
  height = 5,
  dpi = 400
)

ggsave(
  filename = file.path(output_dir, "Supplementary_Figure_S4E_Overall_GSRS_rampup_only.pdf"),
  plot = p_rampup,
  width = 7,
  height = 5
)

ggsave(
  filename = file.path(output_dir, "Supplementary_Figure_S4E_Overall_GSRS_rampup_only.png"),
  plot = p_rampup,
  width = 7,
  height = 5,
  dpi = 400
)

# -----------------------------------------------------------------------------
# Mixed-effects models
# -----------------------------------------------------------------------------

# dat <- combined_summary_long %>%
#   mutate(
#     Time = factor(Time, levels = levels_time),
#     Group = factor(Group, levels = c("Control", "Fiber")),
#     Time_num = as.integer(Time) - 1L
#   )
# 
# # Continuous time index: Baseline = 0, EQU = 1, ..., EOI = 11.
# lmm_all <- lmer(sum ~ Time_num * Group + (1 | Onstudy.ID), data = dat)
# save_model_summary(lmm_all, file.path(output_dir, "GSRS_mixed_model_all_timepoints.txt"))
# 
# # Drop Baseline, keep EOI: EQU = 0, Week1 = 1, ..., EOI = 10.
# dat_no_base <- dat %>%
#   dplyr::filter(Time != "Baseline") %>%
#   droplevels() %>%
#   dplyr::mutate(
#     Time = factor(Time, levels = c(
#       "EQU", "Week1", "Week2", "Week3", "Week4",
#       "Week5", "Week6", "Week7", "Week8", "Week9", "EOI"
#     )),
#     Time_num = as.integer(Time) - 1L
#   )
# 
# lmm_no_base <- lmer(sum ~ Time_num * Group + (1 | Onstudy.ID), data = dat_no_base)
# save_model_summary(lmm_no_base, file.path(output_dir, "GSRS_mixed_model_no_baseline.txt"))
# 
# # Ramp-up only model, matching the second plot: no Baseline and no EOI.
# dat_rampup <- dat %>%
#   dplyr::filter(Time %in% levels_no_base_no_eoi) %>%
#   droplevels() %>%
#   dplyr::mutate(
#     Time = factor(Time, levels = levels_no_base_no_eoi),
#     Time_num = as.integer(Time) - 1L
#   )
# 
# lmm_rampup <- lmer(sum ~ Time_num * Group + (1 | Onstudy.ID), data = dat_rampup)
# save_model_summary(lmm_rampup, file.path(output_dir, "GSRS_mixed_model_rampup_only_no_baseline_no_EOI.txt"))


# Time as a discrete (factor) variable
dat <- combined_summary_long %>%
  mutate(
    Time  = factor(Time, levels = levels_time),
    Group = factor(Group, levels = c("Control", "Fiber"))
  )

# All timepoints: Baseline, EQU, Week1-Week9, EOI
lmm_all <- lmer(sum ~ Time * Group + (1 | Onstudy.ID), data = dat)
save_model_summary(lmm_all, file.path(output_dir, "GSRS_mixed_model_all_timepoints.txt"))

# No Baseline
dat_no_base <- dat %>% filter(Time != "Baseline") %>% droplevels()
lmm_no_base <- lmer(sum ~ Time * Group + (1 | Onstudy.ID), data = dat_no_base)
save_model_summary(lmm_no_base, file.path(output_dir, "GSRS_mixed_model_no_baseline.txt"))

# Ramp-up only: EQU through Week9
dat_rampup <- dat %>% filter(Time %in% levels_no_base_no_eoi) %>% droplevels()
lmm_rampup <- lmer(sum ~ Time * Group + (1 | Onstudy.ID), data = dat_rampup)
#save_model_summary(lmm_rampup, file.path(output_dir, "GSRS_mixed_model_rampup_only_no_baseline_no_EOI.txt"))

# -----------------------------------------------------------------------------
# Annotate all-timepoints plot with the Time x Group interaction p-value
# -----------------------------------------------------------------------------

a_all <- anova(lmm_all, type = 3, ddf = "Satterthwaite")
p_int <- a_all["Time:Group", "Pr(>F)"]
p_label <- ifelse(p_int < 0.001, "p < 0.001", paste0("p = ", sprintf("%.3f", p_int)))

p_all_annot <- p_all +
  scale_x_discrete(labels = c("SC", "RI", paste0("W", 1:10))) +
  annotate("text", x = -Inf, y = -Inf, hjust = -0.2, vjust = -1,
           label = p_label, fontface = "bold", size = 4)

print(p_all_annot)

ggsave(file.path(output_dir, "GSRS_all_timepoints_with_interaction_p.pdf"),
       p_all_annot, width = 7, height = 5)
ggsave(file.path(output_dir, "GSRS_all_timepoints_with_interaction_p.png"),
       p_all_annot, width = 7, height = 5, dpi = 400)
# -----------------------------------------------------------------------------
# Reproducibility
# -----------------------------------------------------------------------------

capture.output(
  sessionInfo(),
  file = file.path(output_dir, "GSRS_sessionInfo.txt")
)

message("GSRS overall analysis complete. Outputs written to: ", normalizePath(output_dir))
