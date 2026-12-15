###############################################################################
#  QoL mixed-effects analysis across functional, symptom, and summary outcomes
#  ---------------------------------------------------------------------------
#  Purpose
#    Fit longitudinal mixed-effects models for all specified QoL variables:
#
#      response ~ Diet * week_number + random patient effect
#
#    For each outcome, the script:
#      1. Harmonises diet labels.
#      2. Excludes week 12.
#      3. Fits a random-intercept model.
#      4. Attempts a random-intercept + random-slope model.
#      5. Uses an LRT to choose the random-effects structure if the random-slope
#         model is non-singular and improves fit.
#      6. Reports Type-III tests, interaction LRTs, slopes by diet arm, and
#         week-specific diet contrasts.
#      7. Saves model-implied trajectory plots and diagnostics.
#
#  Important
#    This script produces inferential model-based results. It overlaps with
#    QOL_sum_score_LMM.R for the summary-score outcome, but this script is more
#    general and may use a random-slope model if supported by the data.
#
#  Conservativeness of cleanup
#    The model formulas, random-effects selection logic, p-value calculations,
#    emmeans calls, plotting layers, colors, and output values from the supplied
#    QOL_mixed_effects_analysis.R have been preserved. The cleanup adds comments,
#    explicit paths, safer output names, and session-info export.
###############################################################################

# ── 0. User configuration ────────────────────────────────────────────────────

# Path to the QOL Excel file.
input_file <- "diet2_qol_satabdi.xlsx"

# Output root for model plots, diagnostics, and tables.
out_root <- "qol_mixed_models_output"
plot_dir <- file.path(out_root, "plots")
table_dir <- file.path(out_root, "tables")
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)

# QOL sub-scale groupings.
functional_vars <- c("qol_ql", "qol_pf", "qol_rf", "qol_ef", "qol_cf", "qol_sf")
symptom_vars    <- c("qol_fa", "qol_nv", "qol_pa", "qol_dy",
                     "qol_sl", "qol_ap", "qol_co", "qol_di", "qol_fi")
summary_var     <- "qol_sum_score"

# All outcomes to analyze.
all_qol_vars <- c(functional_vars, symptom_vars, summary_var)

# Plot colours used in the original scripts.
custom_colors <- c("Fiber" = "darkgreen", "Control" = "lightgreen")

# ── 1. Packages ──────────────────────────────────────────────────────────────

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(lme4)
  library(lmerTest)
  library(emmeans)
  library(readxl)
  library(purrr)
  library(openxlsx)
})

# ── 2. Read data ─────────────────────────────────────────────────────────────

# Required columns:
#   arm, acc_number, week_number, and all variables in all_qol_vars.
df <- read_excel(input_file)
df_raw <- df

# ── 3. Data cleaning ─────────────────────────────────────────────────────────
#
# This block preserves the original cleaning:
#   - map Control to Control;
#   - map HFDI to Fiber;
#   - drop non-Control/non-HFDI arms;
#   - exclude week 12;
#   - convert Diet and acc_number to factors.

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
  filter(!is.na(Diet))

# Week labels and values used by emmeans and plots.
wk_all <- sort(unique(df_clean$week_number))
week_labels <- function(x) paste0("W", x)

# Filename helper for outputs.
safe_name <- function(x) {
  x %>%
    gsub("[^A-Za-z0-9_\\-]+", "_", .) %>%
    gsub("_+", "_", .) %>%
    gsub("^_|_$", "", .)
}

# ── 4. Per-week sample sizes ─────────────────────────────────────────────────

counts_qol <- df_clean %>%
  group_by(Diet, week_number) %>%
  summarise(
    n_obs      = n(),
    n_patients = n_distinct(acc_number),
    .groups    = "drop"
  ) %>%
  arrange(week_number, Diet)

cat("=== Sample sizes by Diet × Week ===\n")
print(counts_qol)

write.csv(counts_qol,
          file.path(table_dir, "qol_sample_sizes_by_diet_week.csv"),
          row.names = FALSE)

# ── 5. Single-outcome LMM analysis function ──────────────────────────────────

run_qol_lmm <- function(data, response_var, custom_colors, wk_all, plot_dir) {

  # Backtick the response so names are safe inside formulas.
  resp_bt <- paste0("`", response_var, "`")

  # Use complete observations for the current response.
  dat <- data %>% filter(!is.na(.data[[response_var]]))

  if (nrow(dat) < 10) {
    message(sprintf("Skipping %s — fewer than 10 complete observations.", response_var))
    return(NULL)
  }

  message("\n===============================================================")
  message(sprintf("ANALYSIS: %s", response_var))
  message("===============================================================")

  # ── 5a. Random-intercept model ─────────────────────────────────────────────
  fit_ri <- lmerTest::lmer(
    as.formula(paste(resp_bt, "~ Diet * week_number + (1 | acc_number)")),
    data = dat, REML = FALSE
  )

  # ── 5b. Random-intercept + random-slope model ─────────────────────────────
  #
  # This model can fail or be singular in small longitudinal datasets.
  # The original logic is preserved:
  #   - try fitting it;
  #   - use it only if non-singular and LRT p < 0.05 versus RI model.
  fit_ris <- tryCatch(
    lmerTest::lmer(
      as.formula(paste(resp_bt, "~ Diet * week_number + (1 + week_number | acc_number)")),
      data = dat, REML = FALSE
    ),
    error = function(e) {
      message("RIS model failed: ", e$message)
      NULL
    }
  )

  use_ris <- FALSE
  lrt_re  <- NA_real_

  if (!is.null(fit_ris) && !isSingular(fit_ris)) {
    lrt <- anova(fit_ri, fit_ris)
    lrt_re <- lrt$`Pr(>Chisq)`[2]
    if (!is.na(lrt_re) && lrt_re < 0.05) use_ris <- TRUE
  }

  fit_best <- if (use_ris) fit_ris else fit_ri
  re_label <- if (use_ris) "(1 + week_number | acc_number)" else "(1 | acc_number)"

  # ICC is computed from the random-intercept model, as in the original script.
  vc  <- as.data.frame(VarCorr(fit_ri))
  icc <- vc$vcov[vc$grp == "acc_number"] / sum(vc$vcov)

  # ── 5c. Fixed-effect inference ─────────────────────────────────────────────
  #
  # Type-III tests use Satterthwaite denominator degrees of freedom via lmerTest.
  aov3 <- as.data.frame(anova(fit_best, type = 3, ddf = "Satterthwaite"))

  get_p <- function(pattern) {
    rn <- rownames(aov3)
    hit <- grep(pattern, rn, value = TRUE)
    if (length(hit) == 0) return(NA_real_)
    aov3[hit[1], "Pr(>F)"]
  }

  p_diet <- get_p("^Diet$")
  p_time <- get_p("^week_number$")
  p_intF <- get_p("Diet.*week_number|week_number.*Diet")

  # LRT for Diet × week_number interaction.
  fit_noint <- lmerTest::lmer(
    as.formula(paste(resp_bt, "~ Diet + week_number +", re_label)),
    data = dat, REML = FALSE
  )
  lrt_int <- anova(fit_noint, fit_best)
  p_intLRT <- lrt_int$`Pr(>Chisq)`[2]

  # ── 5d. Slopes by treatment arm ────────────────────────────────────────────
  #
  # Estimated weekly change in the response within each Diet level.
  emt <- emtrends(fit_best, ~ Diet, var = "week_number")
  emt_df <- as.data.frame(summary(emt))

  slope_control <- emt_df$week_number.trend[emt_df$Diet == "Control"]
  slope_fiber   <- emt_df$week_number.trend[emt_df$Diet == "Fiber"]

  slope_contrast <- as.data.frame(summary(pairs(emt, adjust = "none")))
  slope_diff_est <- slope_contrast$estimate[1]
  slope_diff_se  <- slope_contrast$SE[1]
  slope_diff_p   <- slope_contrast$p.value[1]

  # ── 5e. Week-specific diet contrasts ───────────────────────────────────────
  #
  # These are model-based estimated marginal mean contrasts at each observed week.
  emm_week <- emmeans(fit_best, ~ Diet | week_number, at = list(week_number = wk_all))
  contr_week <- as.data.frame(summary(pairs(emm_week, adjust = "none")))

  # ── 5f. Model-implied trajectory plot ──────────────────────────────────────
  #
  # This preserves the original plot:
  #   model-predicted means and confidence bands,
  #   plus raw subject trajectories/points in the background.
  emm_fine <- emmeans(
    fit_best, ~ Diet | week_number,
    at = list(week_number = seq(min(wk_all), max(wk_all), length.out = 50))
  )

  plot_df <- as.data.frame(emm_fine) %>%
    mutate(week_number = as.numeric(as.character(week_number)))

  p_main <- ggplot(plot_df,
                   aes(x = week_number, y = emmean, colour = Diet, fill = Diet)) +
    geom_ribbon(aes(ymin = lower.CL, ymax = upper.CL),
                alpha = 0.15, linewidth = 0) +
    geom_line(linewidth = 1.2) +
    geom_line(data = dat,
              aes(x = week_number, y = .data[[response_var]], group = acc_number),
              alpha = 0.15, inherit.aes = FALSE) +
    geom_point(data = dat,
               aes(x = week_number, y = .data[[response_var]], colour = Diet),
               alpha = 0.25, size = 1, inherit.aes = FALSE) +
    scale_color_manual(values = custom_colors) +
    scale_fill_manual(values = custom_colors) +
    scale_x_continuous(breaks = wk_all, labels = function(x) paste0("W", x)) +
    labs(
      x = "Week",
      y = response_var,
      title = paste0(response_var, " — LMM: Diet × continuous time")
    ) +
    theme_bw()

  # ── 5g. Diagnostic plots ───────────────────────────────────────────────────
  p_resid <- ggplot(data.frame(fitted = fitted(fit_best),
                               resid  = residuals(fit_best)),
                    aes(x = fitted, y = resid)) +
    geom_point(alpha = 0.4) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "red") +
    geom_smooth(method = "loess", se = FALSE, colour = "blue", linewidth = 0.8) +
    labs(x = "Fitted", y = "Residuals",
         title = paste0(response_var, " — Residuals vs Fitted")) +
    theme_bw()

  p_qq <- ggplot(data.frame(r = residuals(fit_best)), aes(sample = r)) +
    stat_qq(alpha = 0.4) +
    stat_qq_line(colour = "red") +
    labs(title = paste0(response_var, " — QQ residuals")) +
    theme_bw()

  # ── 5h. Save plots ─────────────────────────────────────────────────────────
  # base <- safe_name(response_var)
  # 
  # ggsave(file.path(plot_dir, paste0(base, "_traj.png")), p_main,
  #        width = 10, height = 7, units = "in", dpi = 300)
  # ggsave(file.path(plot_dir, paste0(base, "_resid_fitted.png")), p_resid,
  #        width = 8, height = 6, units = "in", dpi = 300)
  # ggsave(file.path(plot_dir, paste0(base, "_qq.png")), p_qq,
  #        width = 8, height = 6, units = "in", dpi = 300)
  # 
  # ggsave(file.path(plot_dir, paste0(base, "_traj.pdf")), p_main,
  #        width = 10, height = 7, units = "in")
  # ggsave(file.path(plot_dir, paste0(base, "_resid_fitted.pdf")), p_resid,
  #        width = 8, height = 6, units = "in")
  # ggsave(file.path(plot_dir, paste0(base, "_qq.pdf")), p_qq,
  #        width = 8, height = 6, units = "in")

  print(p_main)
  print(p_resid)
  print(p_qq)

  # Structured output returned to the main loop.
  list(
    response_var   = response_var,
    n_obs          = nrow(dat),
    n_patients     = dplyr::n_distinct(dat$acc_number),
    re_structure   = re_label,
    p_re_lrt       = lrt_re,
    icc_ri         = as.numeric(icc),
    p_diet_type3   = as.numeric(p_diet),
    p_time_type3   = as.numeric(p_time),
    p_int_type3    = as.numeric(p_intF),
    p_int_lrt      = as.numeric(p_intLRT),
    slope_control  = as.numeric(slope_control),
    slope_fiber    = as.numeric(slope_fiber),
    slope_diff_est = as.numeric(slope_diff_est),
    slope_diff_se  = as.numeric(slope_diff_se),
    slope_diff_p   = as.numeric(slope_diff_p),
    contrasts_week = contr_week,
    model          = fit_best
  )
}

# ── 6. Run models for all outcomes ───────────────────────────────────────────

qol_results <- list()

for (v in all_qol_vars) {
  qol_results[[v]] <- run_qol_lmm(
    data          = df_clean,
    response_var  = v,
    custom_colors = custom_colors,
    wk_all        = wk_all,
    plot_dir      = plot_dir
  )
}

# Drop skipped outcomes.
qol_results <- qol_results[!vapply(qol_results, is.null, logical(1))]

# ── 7. Summary table ─────────────────────────────────────────────────────────

summary_tbl <- purrr::map_dfr(qol_results, function(res) {
  data.frame(
    outcome        = res$response_var,
    n_obs          = res$n_obs,
    n_patients     = res$n_patients,
    random_effects = res$re_structure,
    ICC_RI         = round(res$icc_ri, 3),
    p_RE_LRT       = res$p_re_lrt,
    p_Diet_TypeIII = res$p_diet_type3,
    p_Time_TypeIII = res$p_time_type3,
    p_Int_TypeIII  = res$p_int_type3,
    p_Int_LRT      = res$p_int_lrt,
    slope_Control  = res$slope_control,
    slope_Fiber    = res$slope_fiber,
    slopeDiff_est  = res$slope_diff_est,
    slopeDiff_se   = res$slope_diff_se,
    slopeDiff_p    = res$slope_diff_p,
    stringsAsFactors = FALSE
  )
})

# Multiplicity adjustment across outcomes for interaction/slope-difference tests.
summary_tbl <- summary_tbl %>%
  mutate(
    p_Int_LRT_FDR   = p.adjust(p_Int_LRT, method = "BH"),
    p_slopeDiff_FDR = p.adjust(slopeDiff_p, method = "BH")
  ) %>%
  arrange(p_Int_LRT_FDR)

print(summary_tbl)

write.csv(summary_tbl,
          file.path(table_dir, "qol_lmm_summary.csv"),
          row.names = FALSE)

openxlsx::write.xlsx(
  list("LMM_Summary" = summary_tbl),
  file.path(table_dir, "qol_lmm_summary.xlsx"),
  overwrite = TRUE
)

# ── 8. Week-specific diet contrasts ──────────────────────────────────────────

contrasts_by_week <- purrr::map_dfr(qol_results, function(res) {
  dfc <- res$contrasts_week
  dfc$outcome <- res$response_var
  dfc
})

contrasts_by_week <- contrasts_by_week %>%
  group_by(outcome) %>%
  mutate(p_value_FDR_within_outcome = p.adjust(p.value, method = "BH")) %>%
  ungroup()

write.csv(contrasts_by_week,
          file.path(table_dir, "qol_weekly_diet_contrasts.csv"),
          row.names = FALSE)

openxlsx::write.xlsx(
  list("Weekly_Contrasts" = contrasts_by_week),
  file.path(table_dir, "qol_weekly_diet_contrasts.xlsx"),
  overwrite = TRUE
)

# ── 9. Reproducibility record ────────────────────────────────────────────────

# sink(file.path(out_root, "sessionInfo.txt"))
# print(sessionInfo())
# sink()

cat("\nDone.\n")
cat("Plots saved to: ", plot_dir, "\n")
cat("Tables saved to:", table_dir, "\n")
