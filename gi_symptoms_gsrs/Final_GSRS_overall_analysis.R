################################################################################
# GSRS_overall_analysis_plot_preserved.R
#
# Purpose:
#   Overall GSRS-IBS score analysis for the manuscript figure.
#
# Main analysis:
#   1. Compute patient-level overall GSRS-IBS score by summing symptom scores at
#      each timepoint for each participant. Visits with no recorded symptom
#      scores are kept as missing (NA), not scored as 0.
#   2. Summarize mean overall GSRS-IBS score by treatment arm and timepoint.
#   3. Add bootstrap 95% confidence intervals for the arm/timepoint means.
#   4. Fit a mixed-effects model for the overall trajectory across all
#      timepoints (Baseline, EQU, Week1-Week9, EOI), with time as a discrete
#      (factor) variable.
#   5. Plot mean GSRS-IBS score by arm across all timepoints, annotated with the
#      Time x Group interaction p-value.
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

# Timepoints in order; EOI is the last timepoint (W10).
levels_time <- c(
  "Baseline", "EQU", "Week1", "Week2", "Week3", "Week4",
  "Week5", "Week6", "Week7", "Week8", "Week9", "EOI"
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

# Symptom scores are summed with na.rm = TRUE. If all symptom items are missing
# for a participant at a timepoint (no visit recorded), the score is kept as
# missing (NA) instead of 0, which is what sum(x, na.rm = TRUE) would return.
sum_original_style <- function(x) {
  x <- as_numeric_clean(x)
  if (all(is.na(x))) return(NA_real_)
  sum(x, na.rm = TRUE)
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
      list(sum = sum_original_style),
      .names = "{.col}_{.fn}"
    ),
    .groups = "drop"
  )

combined_summary_long <- summary_stats_studyID %>%
  pivot_longer(
    cols = -c(Onstudy.ID, Group),
    names_to = c("Time", ".value"),
    names_pattern = "^(Baseline|EQU|Week[0-9]+|EOI)_(sum)$"
  ) %>%
  mutate(
    Time = factor(Time, levels = levels_time),
    Group = factor(Group, levels = c("Control", "Fiber"))
  ) %>%
  arrange(Group, Onstudy.ID, Time)

# -----------------------------------------------------------------------------
# Arm/timepoint means and bootstrap confidence intervals
# -----------------------------------------------------------------------------

boot_results <- combined_summary_long %>%
  group_by(Time, Group) %>%
  summarise(
    Mean_Score = mean(sum, na.rm = TRUE),
    CI_low = bootstrap_ci(sum, n_boot = n_boot)[1],
    CI_high = bootstrap_ci(sum, n_boot = n_boot)[2],
    .groups = "drop"
  ) %>%
  mutate(Time = factor(Time, levels = levels_time))

# -----------------------------------------------------------------------------
# Mixed-effects model: all timepoints, time as a discrete (factor) variable
# -----------------------------------------------------------------------------

lmm_all <- lmer(sum ~ Time * Group + (1 | Onstudy.ID), data = combined_summary_long)

# Time x Group interaction p-value (Type III, Satterthwaite)
a_all <- anova(lmm_all, type = 3, ddf = "Satterthwaite")
p_int <- a_all["Time:Group", "Pr(>F)"]
p_label <- ifelse(p_int < 0.001, "p < 0.001", paste0("p = ", sprintf("%.3f", p_int)))

# -----------------------------------------------------------------------------
# Plot: mean overall GSRS-IBS score by arm, all timepoints, with interaction p
# -----------------------------------------------------------------------------

# Bootstrap 95% CI ribbons; x-axis labels: SC, RI, W1-W10 (EOI = W10).
p_all <- ggplot(boot_results, aes(x = Time, y = Mean_Score, color = Group, group = Group)) +
  geom_line(size = 1.2) +
  geom_point(size = 3) +
  geom_ribbon(aes(ymin = CI_low, ymax = CI_high, fill = Group),
              alpha = 0.2, linetype = "blank") +
  scale_fill_manual(values = c("Fiber" = "#2c5e2e", "Control" = "#a3c14a")) +
  scale_color_manual(values = c("Fiber" = "#2c5e2e", "Control" = "#a3c14a")) +
  scale_x_discrete(labels = c("SC", "RI", paste0("W", 1:10))) +
  theme_minimal() +
  labs(
    title = "",
    x = "",
    y = "Mean GSRS-IBS Score"
  ) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1)
  ) +
  ylim(0, 18) +
  annotate("text", x = -Inf, y = -Inf, hjust = -0.2, vjust = -1,
           label = p_label, fontface = "bold", size = 4)

print(p_all)

# -----------------------------------------------------------------------------
# Save plot (commented out)
# -----------------------------------------------------------------------------

# ggsave(file.path(output_dir, "GSRS_all_timepoints_with_interaction_p.pdf"),
#        p_all, width = 7, height = 5)
# ggsave(file.path(output_dir, "GSRS_all_timepoints_with_interaction_p.png"),
#        p_all, width = 7, height = 5, dpi = 400)

# -----------------------------------------------------------------------------
# Reproducibility
# -----------------------------------------------------------------------------

capture.output(
  sessionInfo(),
  file = file.path(output_dir, "GSRS_sessionInfo.txt")
)

message("GSRS overall analysis complete. Outputs written to: ", normalizePath(output_dir))