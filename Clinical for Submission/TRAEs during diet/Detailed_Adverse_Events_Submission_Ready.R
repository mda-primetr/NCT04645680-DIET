################################################################################
# Detailed adverse events analysis
# Submission-ready analysis script
#
# Current dataset:
#   Clinical_MetaData_revisedforNMsumission_submitted.xlsx
#
# Purpose:
#   This script summarizes detailed adverse-event categories by treatment arm
#   and compares Control vs Fiber for each adverse-event endpoint.
#
# Analysis population:
#   Include patients with:
#     AE_available_1 == 1
#
# Expected sample size after filtering:
#   Control: n = 13
#   Fiber:   n = 27
#
# Required current columns:
#   AE_available_1
#   Arm
#   PPDIOAnygrade
#   PPDIOG34
#   AnyGradeIRAE_LTFU
#   Gr34IRAE_LTFU
#   AnyGrSkin_TRAE
#   Gr34Skin_TRAE
#   AnyGrMSK_TRAE
#   Gr34MSK_TRAE
#   AnyGrEndo_TRAE
#   Gr34Endo_TRAE
#
# Adverse-event coding:
#   1 = Yes / adverse event present
#   0 = No / adverse event absent
#
# Arm coding:
#   The script allows the arm variable to be coded as either:
#     1, C, Control -> Control
#     2, F, Fiber   -> Fiber
#
# Analyses:
#   1. Counts and percentages of each AE endpoint by arm.
#   2. Bootstrap 95% confidence intervals for plotted percentages.
#   3. Fisher exact tests comparing Control vs Fiber for each AE endpoint.
#
# Figure:
#   x-axis = AE endpoint
#   fill   = Arm
#   p-values = Fisher exact tests comparing Control vs Fiber within each AE
#              endpoint.
################################################################################


################################################################################
# 1. Clean workspace and load packages
################################################################################

rm(list = ls())

# Install these packages first if needed:
# install.packages(c("readxl", "dplyr", "tidyr", "ggplot2", "stringr"))

library(readxl)
library(dplyr)
library(tidyr)
library(ggplot2)
library(stringr)


################################################################################
# 2. File paths and analysis settings
################################################################################

input_file <- "/Users/ssaha1/Documents/Diet2.0/Nature_Medicine_submission/Data/Clinical_MetaData_revisedforNMsumission_submitted.xlsx"

output_dir <- "/Users/ssaha1/Documents/Diet2.0/Nature_Medicine_submission/Figures"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# Required column names in the current dataset.
include_var <- "AE_available_1"
arm_var <- "Arm"

ae_vars <- c(
  "PPDIOAnygrade",
  "PPDIOG34",
  "AnyGradeIRAE_LTFU",
  "Gr34IRAE_LTFU",
  "AnyGrSkin_TRAE",
  "Gr34Skin_TRAE",
  "AnyGrMSK_TRAE",
  "Gr34MSK_TRAE",
  "AnyGrEndo_TRAE",
  "Gr34Endo_TRAE"
)

# Plot labels for the AE endpoints.
# The ordering here matches ae_vars.
ae_labels <- c(
  "PPDIOAnygrade"       = "Any Grade\nOverall",
  "PPDIOG34"            = "Grade 3-4\nOverall",
  "AnyGradeIRAE_LTFU"   = "Any Grade\nGI/Hepato",
  "Gr34IRAE_LTFU"       = "Grade 3-4\nGI/Hepato",
  "AnyGrSkin_TRAE"      = "Any Grade\nDermatology",
  "Gr34Skin_TRAE"       = "Grade 3-4\nDermatology",
  "AnyGrMSK_TRAE"       = "Any Grade\nMusculoskeletal",
  "Gr34MSK_TRAE"        = "Grade 3-4\nMusculoskeletal",
  "AnyGrEndo_TRAE"      = "Any Grade\nEndocrinology",
  "Gr34Endo_TRAE"       = "Grade 3-4\nEndocrinology"
)

# Expected arm counts after AE_available_1 == 1 filtering.
# These are used as a safety check only.
expected_counts <- c("Control" = 13L, "Fiber" = 27L)

# Bootstrap settings.
set.seed(12345)
n_boot <- 10000
ci_level <- 0.95


################################################################################
# 3. Helper functions
################################################################################

standardize_binary_01 <- function(x, variable_name) {
  # Standardize binary variables to numeric 0/1.
  #
  # Allowed values:
  #   1, Yes, Y, TRUE  -> 1
  #   0, No, N, FALSE -> 0
  #
  # Missing values, including literal text values such as "NA" or "N/A",
  # are retained as NA.

  x_chr <- str_trim(as.character(x))

  # Treat blank cells and common text encodings of missingness as true missing
  # values. This is needed because Excel files sometimes contain the literal text
  # "NA" instead of an actual missing value.
  x_chr[
    is.na(x_chr) |
      x_chr == "" |
      tolower(x_chr) %in% c("na", "n/a", "nan", "missing", "unknown")
  ] <- NA_character_

  out <- case_when(
    x_chr %in% c("1", "Yes", "YES", "yes", "Y", "y", "TRUE", "True", "true", "T", "t") ~ 1L,
    x_chr %in% c("0", "No", "NO", "no", "N", "n", "FALSE", "False", "false", "F", "f") ~ 0L,
    is.na(x_chr) ~ NA_integer_,
    TRUE ~ NA_integer_
  )

  unexpected <- sort(unique(x_chr[!is.na(x_chr) & is.na(out)]))

  if (length(unexpected) > 0) {
    stop(
      "Unexpected values found in ", variable_name, ": ",
      paste(unexpected, collapse = ", "),
      "\nExpected only 0/1, Yes/No, or TRUE/FALSE."
    )
  }

  out
}


standardize_arm <- function(x) {
  # Standardize treatment arm labels.
  #
  # Allowed values:
  #   1, C, Control -> Control
  #   2, F, Fiber   -> Fiber

  x_chr <- str_trim(as.character(x))
  x_chr[x_chr == ""] <- NA_character_

  out <- case_when(
    x_chr %in% c("1", "C", "Control", "CONTROL", "control") ~ "Control",
    x_chr %in% c("2", "F", "Fiber", "FIBER", "fiber")       ~ "Fiber",
    is.na(x_chr)                                            ~ NA_character_,
    TRUE                                                    ~ NA_character_
  )

  unexpected <- sort(unique(x_chr[!is.na(x_chr) & is.na(out)]))

  if (length(unexpected) > 0) {
    stop(
      "Unexpected values found in Arm: ",
      paste(unexpected, collapse = ", "),
      "\nExpected only 1/2, C/F, or Control/Fiber."
    )
  }

  factor(out, levels = c("Control", "Fiber"))
}


bootstrap_ci_binary <- function(x, n_boot = 10000, ci = 0.95) {
  # Bootstrap percentile confidence interval for a binary proportion.
  #
  # Args:
  #   x: vector coded 0/1, where 1 means AE present and 0 means AE absent.
  #
  # Returns:
  #   Numeric vector c(lower, upper) on the proportion scale.

  x <- as.numeric(x)
  x <- x[!is.na(x)]

  if (length(x) == 0) {
    return(c(lower = NA_real_, upper = NA_real_))
  }

  boot_means <- replicate(
    n_boot,
    mean(sample(x, size = length(x), replace = TRUE))
  )

  alpha <- (1 - ci) / 2

  c(
    lower = unname(quantile(boot_means, probs = alpha, na.rm = TRUE)),
    upper = unname(quantile(boot_means, probs = 1 - alpha, na.rm = TRUE))
  )
}


format_p <- function(p) {
  # Format p-values for plot labels and output tables.

  if (is.na(p)) {
    return(NA_character_)
  }

  if (p < 0.001) {
    return("<0.001")
  }

  sprintf("%.3f", p)
}


################################################################################
# 4. Read dataset and verify required columns
################################################################################

data_raw <- read_excel(input_file)

# Remove completely blank rows only.
# This does not apply the AE analysis filter.
data_raw <- data_raw[rowSums(is.na(data_raw)) < ncol(data_raw), ]

required_columns <- c(include_var, arm_var, ae_vars)
missing_columns <- setdiff(required_columns, names(data_raw))

if (length(missing_columns) > 0) {
  stop(
    "The dataset is missing the following required columns: ",
    paste(missing_columns, collapse = ", ")
  )
}

cat("\nDataset loaded successfully.\n")
cat("Rows:", nrow(data_raw), "\n")
cat("Columns:", ncol(data_raw), "\n\n")

cat("Raw Arm counts before AE availability filtering:\n")
print(table(data_raw[[arm_var]], useNA = "ifany"))
cat("\n")


################################################################################
# 5. Prepare detailed AE analysis dataset
################################################################################

data <- data_raw %>%
  transmute(
    AE_available_1 = standardize_binary_01(.data[[include_var]], include_var),
    Arm = standardize_arm(.data[[arm_var]]),
    across(
      all_of(ae_vars),
      ~ standardize_binary_01(.x, cur_column())
    )
  ) %>%
  filter(AE_available_1 == 1) %>%
  filter(!is.na(Arm)) %>%
  droplevels()

cat("Arm counts after AE_available_1 == 1 filtering:\n")
arm_counts <- table(data$Arm)
print(arm_counts)
cat("\n")

# Check expected counts without changing the data.
observed_counts <- as.integer(arm_counts[names(expected_counts)])
names(observed_counts) <- names(expected_counts)
observed_counts[is.na(observed_counts)] <- 0L

if (any(observed_counts != expected_counts)) {
  warning(
    "Final arm counts do not match expected counts. Expected: ",
    paste(names(expected_counts), expected_counts, sep = " = ", collapse = "; "),
    ". Observed: ",
    paste(names(observed_counts), observed_counts, sep = " = ", collapse = "; "),
    ". Please confirm the AE_available_1 filter and Arm coding."
  )
}

cat("Missing AE values after filtering:\n")
print(
  data %>%
    summarise(across(all_of(ae_vars), ~ sum(is.na(.x)))) %>%
    pivot_longer(everything(), names_to = "AE_endpoint", values_to = "missing_n")
)
cat("\n")


################################################################################
# 6. Create long-format AE dataset
################################################################################

data_long <- data %>%
  select(Arm, all_of(ae_vars)) %>%
  pivot_longer(
    cols = all_of(ae_vars),
    names_to = "Measure",
    values_to = "event"
  ) %>%
  mutate(
    Measure = factor(Measure, levels = ae_vars),
    Measure_label = ae_labels[as.character(Measure)]
  )


################################################################################
# 7. Summary statistics with bootstrap confidence intervals
################################################################################

ae_summary <- data_long %>%
  group_by(Arm, Measure, Measure_label) %>%
  summarise(
    total = sum(!is.na(event)),
    events = sum(event == 1, na.rm = TRUE),
    non_events = sum(event == 0, na.rm = TRUE),
    proportion = ifelse(total > 0, events / total, NA_real_),
    CI = list(bootstrap_ci_binary(event, n_boot = n_boot, ci = ci_level)),
    .groups = "drop"
  ) %>%
  mutate(
    percentage = 100 * proportion,
    lower = 100 * sapply(CI, function(z) z[1]),
    upper = 100 * sapply(CI, function(z) z[2]),
    count_label = paste0(events, "/", total),
    percent_label = paste0(round(percentage, 1), "%")
  )

# Flat version for CSV export.
# write.csv() cannot write list-columns, so remove CI after extracting lower/upper.
ae_summary_export <- ae_summary %>%
  select(-CI)

cat("Detailed AE summary by arm and endpoint:\n")
print(ae_summary_export)
cat("\n")


################################################################################
# 8. Fisher exact tests comparing Control vs Fiber for each AE endpoint
################################################################################

fisher_results <- lapply(ae_vars, function(m) {

  dat_m <- data_long %>%
    filter(Measure == m, !is.na(event)) %>%
    mutate(
      Arm = factor(Arm, levels = c("Control", "Fiber")),
      event = factor(event, levels = c(1, 0), labels = c("Event", "No event"))
    )

  tab <- table(dat_m$Arm, dat_m$event)

  # Ensure the table is 2 x 2 with the intended row/column structure.
  if (!all(dim(tab) == c(2, 2))) {
    return(
      data.frame(
        Measure = m,
        Measure_label = ae_labels[m],
        control_events = NA_integer_,
        control_total = NA_integer_,
        fiber_events = NA_integer_,
        fiber_total = NA_integer_,
        p_value = NA_real_,
        p_label = NA_character_,
        odds_ratio = NA_real_,
        conf_low = NA_real_,
        conf_high = NA_real_,
        note = "Fisher test not run because table was not 2 x 2.",
        stringsAsFactors = FALSE
      )
    )
  }

  fisher_out <- fisher.test(tab)

  data.frame(
    Measure = m,
    Measure_label = ae_labels[m],
    control_events = tab["Control", "Event"],
    control_total = sum(tab["Control", ]),
    fiber_events = tab["Fiber", "Event"],
    fiber_total = sum(tab["Fiber", ]),
    p_value = fisher_out$p.value,
    p_label = paste0("p = ", format_p(fisher_out$p.value)),
    odds_ratio = unname(fisher_out$estimate),
    conf_low = fisher_out$conf.int[1],
    conf_high = fisher_out$conf.int[2],
    note = "",
    stringsAsFactors = FALSE
  )
}) %>%
  bind_rows() %>%
  mutate(
    Measure = factor(Measure, levels = ae_vars)
  )

cat("Fisher exact tests comparing Control vs Fiber for each AE endpoint:\n")
print(fisher_results)
cat("\n")


################################################################################
# 9. Save summary and Fisher test tables
################################################################################

summary_file <- file.path(output_dir, "detailed_adverse_events_summary.csv")
fisher_file <- file.path(output_dir, "detailed_adverse_events_fisher_tests.csv")

write.csv(ae_summary_export, summary_file, row.names = FALSE)
write.csv(fisher_results, fisher_file, row.names = FALSE)

cat("Saved detailed AE summary table to:\n", summary_file, "\n")
cat("Saved Fisher test results to:\n", fisher_file, "\n\n")


################################################################################
# 9A. Create a plot-specific dataset
################################################################################

# For the plot only, remove AE endpoints where either arm has 0 observed events.
# This keeps the summary table and Fisher-test output complete, while avoiding
# categories in the figure where one treatment arm has no events.
#
# Criterion:
#   Keep an AE endpoint only if both Control and Fiber have at least 1 event.
plot_measures <- ae_summary %>%
  group_by(Measure) %>%
  summarise(
    min_events_across_arms = min(events, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  filter(min_events_across_arms > 0) %>%
  pull(Measure) %>%
  as.character()

ae_summary_plot <- ae_summary %>%
  filter(as.character(Measure) %in% plot_measures)

fisher_results_plot <- fisher_results %>%
  filter(as.character(Measure) %in% plot_measures)

cat("AE endpoints included in the plot (both arms have at least 1 event):\n")
print(plot_measures)
cat("\n")

################################################################################
# 10. Create detailed AE plot with Fisher p-values
################################################################################

# Dynamic p-value positions for each AE endpoint.
# The label is placed above the larger CI bar within each endpoint.
plot_y_limit <- max(
  115,
  ceiling(
    (max(c(ae_summary_plot$upper, ae_summary_plot$percentage), na.rm = TRUE) + 20) / 10
  ) * 10
)

pval_data <- ae_summary_plot %>%
  group_by(Measure) %>%
  summarise(
    y_pos = max(c(upper, percentage), na.rm = TRUE) + 8,
    .groups = "drop"
  ) %>%
  left_join(
    fisher_results_plot %>% select(Measure, p_label),
    by = "Measure"
  ) %>%
  mutate(
    y_pos = pmin(y_pos, plot_y_limit - 5)
  )

plot_detailed_ae <- ggplot(
  ae_summary_plot,
  aes(x = Measure, y = percentage, fill = Arm)
) +
  geom_col(
    width = 0.65,
    position = position_dodge(width = 0.75),
    color = "black",
    linewidth = 0.25
  ) +
  geom_errorbar(
    aes(ymin = lower, ymax = upper),
    width = 0.18,
    position = position_dodge(width = 0.75),
    linewidth = 0.35
  ) +
  geom_text(
    aes(label = percent_label),
    position = position_dodge(width = 0.75),
    vjust = -0.5,
    size = 3.2,
    fontface = "bold"
  ) +
  geom_text(
    data = pval_data,
    aes(x = Measure, y = y_pos, label = p_label),
    inherit.aes = FALSE,
    size = 3.1,
    fontface = "bold",
    color = "black"
  ) +
  scale_fill_manual(
    name = "",
    values = c("Control" = "lightgreen", "Fiber" = "darkgreen"),
    labels = c(
      "Control" = paste0("Control (n = ", arm_counts["Control"], ")"),
      "Fiber" = paste0("Fiber (n = ", arm_counts["Fiber"], ")")
    )
  ) +
  scale_x_discrete(labels = ae_labels) +
  scale_y_continuous(
    limits = c(0, plot_y_limit),
    breaks = seq(0, 100, by = 20),
    expand = expansion(mult = c(0, 0.05))
  ) +
  labs(
    x = "",
    y = "Adverse events (%)",
    title = ""
  ) +
  coord_cartesian(clip = "off") +
  theme_minimal(base_size = 12) +
  theme(
    legend.position = "top",
    legend.text = element_text(size = 12, face = "bold"),
    axis.text.x = element_text(size = 9, face = "bold", angle = 45, hjust = 1),
    axis.text.y = element_text(size = 10),
    axis.title.y = element_text(size = 12, face = "bold"),
    plot.margin = margin(t = 10, r = 20, b = 10, l = 10)
  )

print(plot_detailed_ae)


################################################################################
# 11. Save detailed AE plot
################################################################################

plot_pdf <- file.path(output_dir, "detailed_adverse_events_by_arm_with_pvalues.pdf")
plot_png <- file.path(output_dir, "detailed_adverse_events_by_arm_with_pvalues.png")

ggsave(
  filename = plot_pdf,
  plot = plot_detailed_ae,
  width = 12,
  height = 6.5,
  device = "pdf"
)

ggsave(
  filename = plot_png,
  plot = plot_detailed_ae,
  width = 12,
  height = 6.5,
  dpi = 400
)

cat("Saved detailed AE figure to:\n", plot_pdf, "\n")
cat("Saved detailed AE PNG to:\n", plot_png, "\n\n")


################################################################################
# 12. Save session information for reproducibility
################################################################################

session_file <- file.path(output_dir, "detailed_adverse_events_session_info.txt")

sink(session_file)
cat("Detailed adverse events analysis session information\n")
cat("====================================================\n\n")
cat("Input file:\n", input_file, "\n\n")
cat("Analysis filter:\n")
cat("  ", include_var, " == 1\n\n", sep = "")
cat("Required columns:\n")
cat("  Arm: ", arm_var, "\n", sep = "")
cat("  AE endpoints:\n")
print(ae_vars)
cat("\nArm counts after AE_available_1 == 1 filtering:\n")
print(arm_counts)
cat("\nDetailed AE summary by arm and endpoint:\n")
print(ae_summary_export)
cat("\nFisher exact tests comparing Control vs Fiber for each AE endpoint:\n")
print(fisher_results)
cat("\nAE endpoints included in plot:\n")
print(plot_measures)

cat("\nOutput files:\n")
cat("  Summary table: ", summary_file, "\n", sep = "")
cat("  Fisher tests:  ", fisher_file, "\n", sep = "")
cat("  Figure PDF:    ", plot_pdf, "\n", sep = "")
cat("  Figure PNG:    ", plot_png, "\n", sep = "")
cat("\nSession info:\n")
print(sessionInfo())
sink()

cat("Saved session information to:\n", session_file, "\n")

################################################################################
# End of script
################################################################################

