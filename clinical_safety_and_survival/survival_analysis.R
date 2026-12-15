################################################################################
# Kaplan-Meier and Firth Cox survival analyses
#
# Purpose:
#   This script performs survival analyses for the DIET 2.0 clinical metadata:
#     1. All cohorts combined
#     2. Event-free survival (EFS) in the Neoadjuvant cohort
#     3. Recurrence-free survival (RFS) in the Adjuvant cohort
#     4. Progression-free survival (PFS) in the Unresectable cohort
#
# Analyses included:
#   - Kaplan-Meier survival estimates by treatment arm
#   - Median survival time by arm
#   - Log-rank test by arm
#   - Reverse Kaplan-Meier estimate of median follow-up time
#   - Firth penalized Cox proportional hazards model by treatment arm
#   - 12-month EFS landmark summary for the Neoadjuvant cohort
#
# Important coding convention:
#   - Arm is recoded as:
#       C -> Control
#       F -> Fiber
#   - Control is used as the reference group in the Cox model.
#
# Notes:
#   - This script drops rows with missing time, event status, or treatment arm for
#     each endpoint-specific analysis.
#   - The 12-month binary EFS variable excludes patients censored before 12 months,
#     because their 12-month event-free status is unknown.
################################################################################


################################################################################
# 1. Clean workspace and load packages
################################################################################

rm(list = ls())

# Required packages
# Install these first if needed:
# install.packages(c("readxl", "survival", "survminer", "dplyr", "coxphf"))

library(readxl)
library(survival)
library(survminer)
library(dplyr)
library(coxphf)


################################################################################
# 2. User-defined file path and variable names
################################################################################

# Update this path as needed before running the script.
input_file <- "Clinical_MetaData_revisedforNMsumission_submitted.xlsx"

# Column names used in the survival analyses.
# Defining them once here makes the script easier to audit and modify.
cohort_var <- "Cohort"
arm_var    <- "Arm"
time_var   <- "PFS_EFS_RFS_Months"
event_var  <- "Event_Progression_Recurrence_Yes1No0"


################################################################################
# 3. Read and minimally clean the dataset
################################################################################

DIET2_0_Meta_Clinical <- read_excel(input_file)

# Remove rows that are completely blank.
# This preserves rows that have some missing values but may still contain the
# survival variables needed for a specific analysis.
data_raw <- DIET2_0_Meta_Clinical
data_raw <- data_raw[rowSums(is.na(data_raw)) < ncol(data_raw), ]


################################################################################
# 4. Helper function: prepare survival analysis dataset
################################################################################

prepare_survival_data <- function(data,
                                  cohort_value = NULL,
                                  cohort_var = "Cohort",
                                  arm_var = "Arm",
                                  time_var = "PFS_EFS_RFS_Months",
                                  event_var = "Event_Progression_Recurrence_Yes1No0") {
  
  # Optionally subset to a specific clinical cohort.
  # If cohort_value is NULL, all cohorts are retained.
  if (!is.null(cohort_value)) {
    data <- data %>%
      filter(.data[[cohort_var]] == cohort_value)
  }
  
  # Keep only the variables needed for survival analysis.
  # Convert to standard names: time, status, Arm.
  survival_data <- data %>%
    transmute(
      Arm_raw = .data[[arm_var]],
      time    = suppressWarnings(as.numeric(.data[[time_var]])),
      status  = suppressWarnings(as.numeric(.data[[event_var]]))
    ) %>%
    mutate(
      # Recode treatment arm:
      #   C -> Control
      #   F -> Fiber
      Arm = recode(as.character(Arm_raw),
                   "C"       = "Control",
                   "F"       = "Fiber",
                   .default = as.character(Arm_raw)),
      
      # Use Control as the reference group.
      Arm = factor(Arm, levels = c("Control", "Fiber"))
    ) %>%
    select(time, status, Arm) %>%
    # Keep only analyzable rows.
    filter(
      !is.na(time),
      !is.na(status),
      !is.na(Arm),
      time >= 0,
      status %in% c(0, 1)
    ) %>%
    droplevels()
  
  return(survival_data)
}


################################################################################
# 5. Helper function: run Kaplan-Meier, log-rank, reverse KM, and Firth Cox model
################################################################################

run_survival_analysis <- function(survival_data,
                                  analysis_name,
                                  plot_title,
                                  ylab,
                                  show_plot = TRUE) {
  
  cat("\n")
  cat("====================================================================\n")
  cat(analysis_name, "\n")
  cat("====================================================================\n\n")
  
  # Basic sample size and event counts by arm.
  cat("Sample size and event counts by arm:\n")
  print(
    survival_data %>%
      group_by(Arm) %>%
      summarise(
        n = n(),
        events = sum(status == 1),
        censored = sum(status == 0),
        .groups = "drop"
      )
  )
  cat("\n")
  
  # Kaplan-Meier model by treatment arm.
  km_fit <- survfit(Surv(time, status) ~ Arm, data = survival_data)
  
  cat("Kaplan-Meier median survival by arm:\n")
  print(summary(km_fit)$table[, "median"])
  cat("\n")
  
  # Log-rank test comparing treatment arms.
  # This is the same test displayed by ggsurvplot(pval = TRUE).
  logrank_fit <- survdiff(Surv(time, status) ~ Arm, data = survival_data)
  logrank_p <- 1 - pchisq(logrank_fit$chisq, df = length(logrank_fit$n) - 1)
  
  cat("Log-rank test:\n")
  print(logrank_fit)
  cat("Log-rank p-value:", logrank_p, "\n\n")
  
  # Reverse Kaplan-Meier estimator for median follow-up.
  # Standard survival analysis convention:
  #   status = 1 indicates event
  #   status = 0 indicates censoring
  # Reverse KM treats censoring times as events and event times as censored.
  reverse_km_fit <- survfit(Surv(time, 1 - status) ~ 1, data = survival_data)
  
  cat("Reverse Kaplan-Meier estimate of follow-up time:\n")
  print(reverse_km_fit)
  cat("\n")
  
  # Firth penalized Cox proportional hazards model.
  # This is useful for small samples, sparse events, or separation.
  # Control is the reference arm because Arm was factored as c('Control', 'Fiber').
  cox_firth <- tryCatch(
    coxphf(Surv(time, status) ~ Arm, data = survival_data),
    error = function(e) e
  )
  
  cat("Firth penalized Cox proportional hazards model:\n")
  if (inherits(cox_firth, "error")) {
    cat("Cox Firth model failed with error:\n")
    print(cox_firth$message)
  } else {
    print(summary(cox_firth))
  }
  cat("\n")
  
  # Kaplan-Meier plot.
  km_plot <- ggsurvplot(
    km_fit,
    data = survival_data,
    risk.table = TRUE,
    pval = TRUE,
    conf.int = TRUE,
    
    # Use an unnamed palette in the same order as the Arm factor levels:
    #   1. Control = lightgreen
    #   2. Fiber   = darkgreen
    #
    # This avoids a common survminer/ggplot issue where the internal strata
    # labels are stored as "Arm=Control" and "Arm=Fiber", which may not match
    # a named palette such as c("Control" = ..., "Fiber" = ...).
    palette = c("lightgreen", "darkgreen"),
    legend.title = "Arm",
    legend.labs = c("Control", "Fiber"),
    
    title = plot_title,
    xlab = "Time (Months)",
    ylab = ylab
  )
  
  if (show_plot) {
    print(km_plot)
  }
  
  # Return all model objects so results can be extracted later if needed.
  return(
    list(
      data = survival_data,
      km_fit = km_fit,
      logrank_fit = logrank_fit,
      logrank_p = logrank_p,
      reverse_km_fit = reverse_km_fit,
      cox_firth = cox_firth,
      km_plot = km_plot
    )
  )
}


################################################################################
# 6. Overall survival analysis across all cohorts
################################################################################

# The endpoint column is named PFS_EFS_RFS_Months and is interpreted according
# to cohort. This overall analysis therefore combines the cohort-specific
# endpoint definitions into a pooled analysis.
data_all <- prepare_survival_data(
  data = data_raw,
  cohort_value = NULL,
  cohort_var = cohort_var,
  arm_var = arm_var,
  time_var = time_var,
  event_var = event_var
)

results_all <- run_survival_analysis(
  survival_data = data_all,
  analysis_name = "All cohorts combined",
  plot_title = "All Cohorts",
  ylab = "Survival Probability"
)


################################################################################
# 7. Event-free survival analysis: Neoadjuvant cohort
################################################################################

data_EFS <- prepare_survival_data(
  data = data_raw,
  cohort_value = "Neoadjuvant",
  cohort_var = cohort_var,
  arm_var = arm_var,
  time_var = time_var,
  event_var = event_var
)

results_EFS <- run_survival_analysis(
  survival_data = data_EFS,
  analysis_name = "Event-Free Survival: Neoadjuvant cohort",
  plot_title = "Event-Free Survival",
  ylab = "Event-Free Survival Probability"
)


################################################################################
# 8. Twelve-month EFS summary for Neoadjuvant cohort
################################################################################

landmark_time <- 12

# Correct definition of event-free status at 12 months:
#
#   Event-free at 12 months = Yes:
#       Patient has no event before or at 12 months and is followed at least
#       through 12 months.
#
#   Event-free at 12 months = No:
#       Patient has an event at or before 12 months.
#
#   Unknown:
#       Patient is censored before 12 months. These subjects should not be
#       counted as either event-free or not event-free at 12 months in a crude
#       binary landmark table because their 12-month status is not observed.
#
# Note:
#   The Kaplan-Meier estimate at 12 months is generally preferable because it
#   properly accounts for censoring.
data_EFS_12mo <- data_EFS %>%
  mutate(
    EFS_12mo = case_when(
      status == 1 & time <= landmark_time ~ "No",
      time > landmark_time                ~ "Yes",
      time == landmark_time & status == 0 ~ "Yes",
      status == 0 & time < landmark_time  ~ NA_character_,
      TRUE                               ~ NA_character_
    ),
    EFS_12mo = factor(EFS_12mo, levels = c("Yes", "No"))
  )

cat("\n")
cat("====================================================================\n")
cat("Twelve-month EFS summary: Neoadjuvant cohort\n")
cat("====================================================================\n\n")

cat("Crude 12-month EFS table by arm, excluding patients censored before 12 months:\n")
efs_12mo_table <- table(data_EFS_12mo$Arm, data_EFS_12mo$EFS_12mo, useNA = "no")
print(efs_12mo_table)
cat("\n")

cat("Fisher's exact test for crude 12-month EFS by arm:\n")
if (all(dim(efs_12mo_table) == c(2, 2))) {
  print(fisher.test(efs_12mo_table))
} else {
  cat("Fisher's exact test not run because the 12-month table is not 2 x 2.\n")
}
cat("\n")

cat("Kaplan-Meier estimate of EFS at 12 months by arm:\n")
efs_km_12mo <- summary(results_EFS$km_fit, times = landmark_time)

efs_km_12mo_summary <- data.frame(
  Arm = gsub("Arm=", "", efs_km_12mo$strata),
  time_months = efs_km_12mo$time,
  survival = efs_km_12mo$surv,
  lower_95_CI = efs_km_12mo$lower,
  upper_95_CI = efs_km_12mo$upper
)

print(efs_km_12mo_summary)
cat("\n")


################################################################################
# 9. Recurrence-free survival analysis: Adjuvant cohort
################################################################################

data_RFS <- prepare_survival_data(
  data = data_raw,
  cohort_value = "Adjuvant",
  cohort_var = cohort_var,
  arm_var = arm_var,
  time_var = time_var,
  event_var = event_var
)

results_RFS <- run_survival_analysis(
  survival_data = data_RFS,
  analysis_name = "Recurrence-Free Survival: Adjuvant cohort",
  plot_title = "Recurrence-Free Survival",
  ylab = "Recurrence-Free Survival Probability"
)


################################################################################
# 10. Progression-free survival analysis: Melanoma Unresectable cohort
################################################################################

# The input dataset is assumed to already contain the intended filtered analysis
# population. Therefore, no additional IIT inclusion/exclusion filtering is
# applied here.
data_PFS <- prepare_survival_data(
  data = data_raw,
  cohort_value = "Unresectable",
  cohort_var = cohort_var,
  arm_var = arm_var,
  time_var = time_var,
  event_var = event_var
)

results_PFS <- run_survival_analysis(
  survival_data = data_PFS,
  analysis_name = "Progression-Free Survival: Unresectable cohort",
  plot_title = "Progression-Free Survival",
  ylab = "Progression-Free Survival Probability"
)


################################################################################
# 11. Optional: collect key output objects
################################################################################

# The following list stores all primary outputs in one object.
# This is useful if the script is sourced and results need to be inspected later.
survival_results <- list(
  all_cohorts = results_all,
  EFS_neoadjuvant = results_EFS,
  EFS_12month_summary = efs_km_12mo_summary,
  RFS_adjuvant = results_RFS,
  PFS_unresectable = results_PFS
)

extract_pvals <- function(res, name) {
  data.frame(
    Analysis  = name,
    LogRank_p = round(res$logrank_p, 3),
    Firth_HR  = round(exp(res$cox_firth$coefficients), 3),
    Firth_LCI = round(res$cox_firth$ci.lower, 3),
    Firth_UCI = round(res$cox_firth$ci.upper, 3),
    Firth_p   = round(res$cox_firth$prob, 3),
    row.names = NULL
  )
}

pval_summary <- rbind(
  extract_pvals(results_PFS, "PFS: Unresectable"),
  extract_pvals(results_EFS, "EFS: Neoadjuvant"),
  extract_pvals(results_RFS, "RFS: Adjuvant"),
  extract_pvals(results_all, "All cohorts")
)
print(pval_summary)


################################################################################
# 12. Save session info
################################################################################

output_dir <- "output"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

writeLines(
  capture.output(sessionInfo()),
  file.path(output_dir, "survival_analysis_session_info.txt")
)
################################################################################
# End of script
################################################################################
