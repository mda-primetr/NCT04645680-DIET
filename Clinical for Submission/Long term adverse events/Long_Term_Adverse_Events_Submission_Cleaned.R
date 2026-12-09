################################################################################
# Long-term adverse events during diet: submission-ready analysis script
#
# Current dataset:
#   Clinical_MetaData_revisedforNMsumission_submitted.xlsx
#
# Analysis population:
#   The current dataset is assumed to already contain the intended filtered
#   analysis population. Therefore, this script does NOT apply an Include == 1
#   filter and does NOT use old column positions or old column names.
#
# Required current columns:
#   Arm
#   AnyGradeIRAE_LTFU
#   Gr34IRAE_LTFU
#
# Arm coding:
#   C -> Control
#   F -> Fiber
#
# AE coding:
#   1 = Yes / adverse event present
#   0 = No / adverse event absent
#
# Figures:
#   Plot 1: Clustered by arm
#       x-axis = Arm
#       fill   = AE grade
#       p-values compare Any Grade vs Grade 3-4 within each arm.
#       Because both AE indicators are measured on the same patients, this uses
#       an exact paired McNemar/binomial test based on discordant pairs.
#
#   Plot 2: Clustered by AE grade
#       x-axis = AE grade
#       fill   = Arm
#       p-values compare Control vs Fiber within each AE grade.
#       This uses Fisher's exact test because the arms are independent groups.
#
################################################################################


################################################################################
# 1. Clean workspace and load packages
################################################################################

rm(list = ls())

# Install these first if needed:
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

# Required current column names.
# No fallback to old names or old column positions is used in this script.
arm_var <- "Arm"
anygrade_var <- "AnyGradeIRAE_LTFU"
g34_var <- "Gr34IRAE_LTFU"

# Expected counts from the current already-filtered dataset.
# These are printed and checked only as a safeguard.
expected_counts <- c("Control" = 15L, "Fiber" = 28L)

# Bootstrap settings for CI bars.
set.seed(12345)
n_boot <- 10000
ci_level <- 0.95


################################################################################
# 3. Helper functions
################################################################################

bootstrap_ci <- function(x, n_boot = 10000, ci = 0.95) {
  # Bootstrap percentile confidence interval for a binary proportion.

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


standardize_arm <- function(x) {
  # Standardize arm coding to final figure labels.

  x_chr <- str_trim(as.character(x))
  x_chr[x_chr == ""] <- NA_character_

  out <- case_when(
    x_chr == "C" ~ "Control",
    x_chr == "F" ~ "Fiber",
    x_chr == "Control" ~ "Control",
    x_chr == "Fiber" ~ "Fiber",
    TRUE ~ NA_character_
  )

  unexpected <- sort(unique(x_chr[!is.na(x_chr) & is.na(out)]))

  if (length(unexpected) > 0) {
    stop(
      "Unexpected values found in Arm: ",
      paste(unexpected, collapse = ", "),
      "\nExpected only C, F, Control, or Fiber."
    )
  }

  factor(out, levels = c("Control", "Fiber"))
}


standardize_binary_01 <- function(x, variable_name) {
  # Standardize binary AE variables to numeric 0/1.

  x_chr <- str_trim(as.character(x))
  x_chr[x_chr == ""] <- NA_character_

  out <- case_when(
    x_chr %in% c("1", "Yes", "YES", "yes", "Y", "y") ~ 1L,
    x_chr %in% c("0", "No", "NO", "no", "N", "n") ~ 0L,
    is.na(x_chr) ~ NA_integer_,
    TRUE ~ NA_integer_
  )

  unexpected <- sort(unique(x_chr[!is.na(x_chr) & is.na(out)]))

  if (length(unexpected) > 0) {
    stop(
      "Unexpected values found in ", variable_name, ": ",
      paste(unexpected, collapse = ", "),
      "\nExpected only 0/1 or Yes/No."
    )
  }

  out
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


exact_mcnemar_binom_p <- function(anygrade, g34) {
  # Exact paired McNemar/binomial p-value for comparing Any Grade vs Grade 3-4
  # within the same arm.
  #
  # The two outcomes are measured on the same patients, so an independent
  # two-sample proportion test is not appropriate.
  #
  # Discordant pairs:
  #   b = AnyGrade = 1 and G34 = 0
  #   c = AnyGrade = 0 and G34 = 1
  #
  # If Grade 3-4 is a subset of Any Grade, c should usually be 0.

  dat <- data.frame(anygrade = anygrade, g34 = g34) %>%
    filter(!is.na(anygrade), !is.na(g34))

  b <- sum(dat$anygrade == 1 & dat$g34 == 0)
  c <- sum(dat$anygrade == 0 & dat$g34 == 1)

  if ((b + c) == 0) {
    return(1)
  }

  binom.test(x = min(b, c), n = b + c, p = 0.5)$p.value
}


################################################################################
# 4. Read current dataset and verify required columns
################################################################################

data_raw <- read_excel(input_file)

# Remove completely blank rows.
data_raw <- data_raw[rowSums(is.na(data_raw)) < ncol(data_raw), ]

required_columns <- c(arm_var, anygrade_var, g34_var)
missing_columns <- setdiff(required_columns, names(data_raw))

if (length(missing_columns) > 0) {
  stop(
    "The current dataset is missing the following required columns: ",
    paste(missing_columns, collapse = ", ")
  )
}

cat("\nDataset loaded successfully.\n")
cat("Rows:", nrow(data_raw), "\n")
cat("Columns:", ncol(data_raw), "\n\n")

cat("Raw Arm counts before recoding:\n")
print(table(data_raw[[arm_var]], useNA = "ifany"))
cat("\n")


################################################################################
# 5. Prepare current-data analysis dataset
################################################################################

data <- data_raw %>%
  transmute(
    Arm = standardize_arm(.data[[arm_var]]),
    AnyGradeIRAE_LTFU = standardize_binary_01(.data[[anygrade_var]], anygrade_var),
    Gr34IRAE_LTFU = standardize_binary_01(.data[[g34_var]], g34_var)
  ) %>%
  filter(!is.na(Arm)) %>%
  droplevels()

cat("Final Arm counts used in the analysis:\n")
arm_counts <- table(data$Arm)
print(arm_counts)
cat("\n")

# Check expected counts, but do not filter anything.
observed_counts <- as.integer(arm_counts[names(expected_counts)])
names(observed_counts) <- names(expected_counts)
observed_counts[is.na(observed_counts)] <- 0L

if (any(observed_counts != expected_counts)) {
  warning(
    "Final arm counts do not match expected counts. Expected: ",
    paste(names(expected_counts), expected_counts, sep = " = ", collapse = "; "),
    ". Observed: ",
    paste(names(observed_counts), observed_counts, sep = " = ", collapse = "; "),
    ". Please confirm that the current dataset is the intended analysis population."
  )
}

cat("Missing AE values in final analysis dataset:\n")
print(
  data %>%
    summarise(
      missing_anygrade = sum(is.na(AnyGradeIRAE_LTFU)),
      missing_g34 = sum(is.na(Gr34IRAE_LTFU))
    )
)
cat("\n")


################################################################################
# 6. Create long-format data
################################################################################

data_long <- data %>%
  pivot_longer(
    cols = c(AnyGradeIRAE_LTFU, Gr34IRAE_LTFU),
    names_to = "Measure",
    values_to = "event"
  ) %>%
  mutate(
    Measure = recode(
      Measure,
      "AnyGradeIRAE_LTFU" = "AnyGrade",
      "Gr34IRAE_LTFU" = "G34"
    ),
    Measure = factor(Measure, levels = c("AnyGrade", "G34"))
  )


################################################################################
# 7. Summary statistics with bootstrap confidence intervals
################################################################################

data_summary_boot <- data_long %>%
  group_by(Arm, Measure) %>%
  summarise(
    total = sum(!is.na(event)),
    ones = sum(event == 1, na.rm = TRUE),
    zeros = sum(event == 0, na.rm = TRUE),
    proportion = ones / total,
    CI = list(bootstrap_ci(event, n_boot = n_boot, ci = ci_level)),
    .groups = "drop"
  ) %>%
  mutate(
    percentage = 100 * proportion,
    lower = 100 * sapply(CI, function(x) x[1]),
    upper = 100 * sapply(CI, function(x) x[2]),
    count_label = paste0(ones, "/", total),
    percent_label = paste0(round(percentage, 1), "%")
  )

cat("Long-term irAE summary by arm and AE grade:\n")
print(data_summary_boot)
cat("\n")


################################################################################
# 8. Between-arm tests: Control vs Fiber within each AE grade
################################################################################

# These p-values belong on Plot 2, where x-axis = AE grade and fill = Arm.

between_arm_tests <- lapply(levels(data_long$Measure), function(m) {

  dat_m <- data_long %>%
    filter(Measure == m, !is.na(event)) %>%
    mutate(
      event = factor(event, levels = c(1, 0), labels = c("Event", "No event")),
      Arm = factor(Arm, levels = c("Control", "Fiber"))
    )

  tab <- table(dat_m$Arm, dat_m$event)

  fisher_out <- fisher.test(tab)

  data.frame(
    Measure = m,
    test_description = "Control vs Fiber within AE grade",
    control_events = tab["Control", "Event"],
    control_total = sum(tab["Control", ]),
    fiber_events = tab["Fiber", "Event"],
    fiber_total = sum(tab["Fiber", ]),
    p_value = fisher_out$p.value,
    p_label = paste0("p = ", format_p(fisher_out$p.value)),
    odds_ratio = unname(fisher_out$estimate),
    conf_low = fisher_out$conf.int[1],
    conf_high = fisher_out$conf.int[2],
    stringsAsFactors = FALSE
  )
}) %>%
  bind_rows() %>%
  mutate(
    Measure = factor(Measure, levels = c("AnyGrade", "G34")),
    Measure_label = recode(
      as.character(Measure),
      "AnyGrade" = "Any Grade",
      "G34" = "Grade 3-4"
    )
  )

cat("Between-arm Fisher exact tests, Control vs Fiber within each AE grade:\n")
print(between_arm_tests)
cat("\n")


################################################################################
# 9. Within-arm tests: Any Grade vs Grade 3-4 within each arm
################################################################################

# These p-values belong on Plot 1, where x-axis = Arm and fill = AE grade.
# Because Any Grade and Grade 3-4 are measured on the same patients, this uses
# an exact paired McNemar/binomial test rather than an independent prop.test().

within_arm_tests <- lapply(levels(data$Arm), function(a) {

  dat_a <- data %>%
    filter(Arm == a)

  p <- exact_mcnemar_binom_p(
    anygrade = dat_a$AnyGradeIRAE_LTFU,
    g34 = dat_a$Gr34IRAE_LTFU
  )

  discordant_any_only <- sum(
    dat_a$AnyGradeIRAE_LTFU == 1 &
      dat_a$Gr34IRAE_LTFU == 0,
    na.rm = TRUE
  )

  discordant_g34_only <- sum(
    dat_a$AnyGradeIRAE_LTFU == 0 &
      dat_a$Gr34IRAE_LTFU == 1,
    na.rm = TRUE
  )

  data.frame(
    Arm = a,
    test_description = "Any Grade vs Grade 3-4 within arm",
    n = nrow(dat_a),
    anygrade_events = sum(dat_a$AnyGradeIRAE_LTFU == 1, na.rm = TRUE),
    g34_events = sum(dat_a$Gr34IRAE_LTFU == 1, na.rm = TRUE),
    anygrade_only_discordant = discordant_any_only,
    g34_only_discordant = discordant_g34_only,
    p_value = p,
    p_label = paste0("p = ", format_p(p)),
    stringsAsFactors = FALSE
  )
}) %>%
  bind_rows() %>%
  mutate(
    Arm = factor(Arm, levels = c("Control", "Fiber"))
  )

cat("Within-arm exact paired tests, Any Grade vs Grade 3-4 within each arm:\n")
print(within_arm_tests)
cat("\n")


################################################################################
# 10. Save summary and test-result tables
################################################################################

summary_file <- file.path(output_dir, "long_term_adverse_events_summary.csv")
between_arm_file <- file.path(output_dir, "long_term_adverse_events_between_arm_fisher_tests.csv")
within_arm_file <- file.path(output_dir, "long_term_adverse_events_within_arm_paired_tests.csv")

# The data_summary_boot object contains a list-column named CI because the
# bootstrap confidence interval is stored as c(lower, upper) before being
# extracted into numeric columns. Base R write.csv() cannot write list-columns,
# so we create a flat export version of the table after lower and upper have
# already been extracted.
data_summary_export <- data_summary_boot %>%
  select(-CI)

write.csv(data_summary_export, summary_file, row.names = FALSE)
write.csv(between_arm_tests, between_arm_file, row.names = FALSE)
write.csv(within_arm_tests, within_arm_file, row.names = FALSE)

cat("Saved summary table to:\n", summary_file, "\n")
cat("Saved between-arm Fisher tests to:\n", between_arm_file, "\n")
cat("Saved within-arm paired tests to:\n", within_arm_file, "\n\n")


################################################################################
# 11. Shared plot labels and y-axis settings
################################################################################

arm_labels <- c(
  "Control" = paste0("Control (20 g/d)\n(n = ", arm_counts["Control"], ")"),
  "Fiber"   = paste0("High fiber (30-50 g/d)\n(n = ", arm_counts["Fiber"], ")")
)

measure_labels <- c(
  "AnyGrade" = "Any Grade",
  "G34" = "Grade 3-4"
)

plot_y_limit <- max(
  115,
  ceiling((max(c(data_summary_boot$upper, data_summary_boot$percentage), na.rm = TRUE) + 20) / 10) * 10
)


################################################################################
# 12. Plot 1: AE bars clustered by arm, with within-arm p-values
################################################################################

# Plot 1 answers:
#   Within Control, are Any Grade and Grade 3-4 proportions different?
#   Within Fiber, are Any Grade and Grade 3-4 proportions different?
#
# This is the old pp-style plot with p-values specific to each arm.

pval_data_arm_plot <- data_summary_boot %>%
  group_by(Arm) %>%
  summarise(
    y_pos = max(c(upper, percentage), na.rm = TRUE) + 8,
    .groups = "drop"
  ) %>%
  left_join(
    within_arm_tests %>% select(Arm, p_label),
    by = "Arm"
  ) %>%
  mutate(
    y_pos = pmin(y_pos, plot_y_limit - 5)
  )

plot_by_arm <- ggplot(
  data_summary_boot,
  aes(x = Arm, y = percentage, fill = Measure)
) +
  geom_col(
    width = 0.45,
    position = position_dodge(width = 0.55),
    color = "black",
    linewidth = 0.25
  ) +
  geom_errorbar(
    aes(ymin = lower, ymax = upper),
    width = 0.18,
    position = position_dodge(width = 0.55),
    linewidth = 0.35
  ) +
  geom_text(
    aes(label = percent_label),
    position = position_dodge(width = 0.55),
    vjust = -0.5,
    size = 4,
    fontface = "bold"
  ) +
  geom_text(
    data = pval_data_arm_plot,
    aes(x = Arm, y = y_pos, label = p_label),
    inherit.aes = FALSE,
    size = 4,
    fontface = "bold",
    color = "black"
  ) +
  scale_fill_manual(
    name = "",
    values = c("AnyGrade" = "dodgerblue", "G34" = "firebrick"),
    labels = c("Any Grade", "Grade 3-4")
  ) +
  scale_x_discrete(labels = arm_labels) +
  scale_y_continuous(
    limits = c(0, plot_y_limit),
    breaks = seq(0, 100, by = 20),
    expand = expansion(mult = c(0, 0.05))
  ) +
  labs(
    x = "",
    y = "irAEs (%)",
    title = ""
  ) +
  coord_cartesian(clip = "off") +
  theme_minimal(base_size = 12) +
  theme(
    axis.text.x = element_text(size = 12, face = "bold"),
    axis.text.y = element_text(size = 11),
    axis.title.y = element_text(size = 12, face = "bold"),
    legend.text = element_text(size = 12, face = "bold"),
    legend.position = "top",
    plot.margin = margin(t = 10, r = 20, b = 10, l = 10)
  )

print(plot_by_arm)


################################################################################
# 13. Plot 2: AE-grade plot, with between-arm p-values
################################################################################

# Plot 2 answers:
#   Within Any Grade, do Control and Fiber differ?
#   Within Grade 3-4, do Control and Fiber differ?
#
# This is the restored old ppp-style plot with the correct between-arm p-values.

pval_data_grade_plot <- data_summary_boot %>%
  group_by(Measure) %>%
  summarise(
    y_pos = max(c(upper, percentage), na.rm = TRUE) + 8,
    .groups = "drop"
  ) %>%
  left_join(
    between_arm_tests %>% select(Measure, p_label),
    by = "Measure"
  ) %>%
  mutate(
    y_pos = pmin(y_pos, plot_y_limit - 5)
  )

plot_by_grade <- ggplot(
  data_summary_boot,
  aes(x = Measure, y = percentage, fill = Arm)
) +
  geom_col(
    width = 0.45,
    position = position_dodge(width = 0.55),
    color = "black",
    linewidth = 0.25
  ) +
  geom_errorbar(
    aes(ymin = lower, ymax = upper),
    width = 0.18,
    position = position_dodge(width = 0.55),
    linewidth = 0.35
  ) +
  geom_text(
    aes(label = percent_label),
    position = position_dodge(width = 0.55),
    vjust = -0.5,
    size = 4,
    fontface = "bold"
  ) +
  geom_text(
    data = pval_data_grade_plot,
    aes(x = Measure, y = y_pos, label = p_label),
    inherit.aes = FALSE,
    size = 4,
    fontface = "bold",
    color = "black"
  ) +
  scale_fill_manual(
    name = "",
    values = c("Control" = "lightgreen", "Fiber" = "darkgreen"),
    labels = c("Control (20 g/d)", "High fiber (30-50 g/d)")
  ) +
  scale_x_discrete(labels = measure_labels) +
  scale_y_continuous(
    limits = c(0, plot_y_limit),
    breaks = seq(0, 100, by = 20),
    expand = expansion(mult = c(0, 0.05))
  ) +
  labs(
    x = "",
    y = "irAEs (%)",
    title = ""
  ) +
  coord_cartesian(clip = "off") +
  theme_minimal(base_size = 12) +
  theme(
    axis.text.x = element_text(size = 12, face = "bold"),
    axis.text.y = element_text(size = 11),
    axis.title.y = element_text(size = 12, face = "bold"),
    legend.text = element_text(size = 12, face = "bold"),
    legend.position = "top",
    plot.margin = margin(t = 10, r = 20, b = 10, l = 10)
  )

print(plot_by_grade)


################################################################################
# 14. Save both figures
################################################################################

plot_by_arm_pdf <- file.path(output_dir, "long_term_adverse_events_by_arm_with_within_arm_pvalues.pdf")
plot_by_arm_png <- file.path(output_dir, "long_term_adverse_events_by_arm_with_within_arm_pvalues.png")

plot_by_grade_pdf <- file.path(output_dir, "long_term_adverse_events_by_grade_with_between_arm_pvalues.pdf")
plot_by_grade_png <- file.path(output_dir, "long_term_adverse_events_by_grade_with_between_arm_pvalues.png")

ggsave(
  filename = plot_by_arm_pdf,
  plot = plot_by_arm,
  width = 8,
  height = 6,
  device = "pdf"
)

ggsave(
  filename = plot_by_arm_png,
  plot = plot_by_arm,
  width = 8,
  height = 6,
  dpi = 400
)

ggsave(
  filename = plot_by_grade_pdf,
  plot = plot_by_grade,
  width = 8,
  height = 6,
  device = "pdf"
)

ggsave(
  filename = plot_by_grade_png,
  plot = plot_by_grade,
  width = 8,
  height = 6,
  dpi = 400
)

cat("Saved Plot 1, by arm with within-arm p-values, to:\n", plot_by_arm_pdf, "\n")
cat("Saved Plot 2, by AE grade with between-arm p-values, to:\n", plot_by_grade_pdf, "\n\n")


################################################################################
# 15. Save session information for reproducibility
################################################################################

session_file <- file.path(output_dir, "long_term_adverse_events_session_info.txt")

sink(session_file)
cat("Long-term adverse events analysis session information\n")
cat("=====================================================\n\n")
cat("Input file:\n", input_file, "\n\n")
cat("Required current columns:\n")
cat("  Arm:           ", arm_var, "\n")
cat("  Any Grade AE:  ", anygrade_var, "\n")
cat("  Grade 3-4 AE:  ", g34_var, "\n\n")
cat("Final arm counts used in analysis:\n")
print(arm_counts)
cat("\nLong-term irAE summary by arm and AE grade:\n")
print(data_summary_export)
cat("\nBetween-arm Fisher exact tests, Control vs Fiber within each AE grade:\n")
print(between_arm_tests)
cat("\nWithin-arm exact paired tests, Any Grade vs Grade 3-4 within each arm:\n")
print(within_arm_tests)
cat("\nSession info:\n")
print(sessionInfo())
sink()

cat("Saved session information to:\n", session_file, "\n")

################################################################################
# End of script
################################################################################
