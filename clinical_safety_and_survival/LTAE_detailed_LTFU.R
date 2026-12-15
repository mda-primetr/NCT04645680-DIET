################################################################################
# Detailed adverse events by arm: Control vs Fiber
#
# Population: AE_available_1 == 1
# Output: bar plot by AE endpoint (fill = Arm), bootstrap 95% CI bars,
#         Fisher exact p-values comparing Control vs Fiber within each endpoint.
#         Endpoints where either arm has 0 events are omitted from the plot.
################################################################################

library(readxl)
library(dplyr)
library(tidyr)
library(ggplot2)
library(stringr)

input_file <- "Clinical_MetaData_revisedforNMsumission_submitted.xlsx"

set.seed(12345)
n_boot <- 10000

# Arm palette (color-blind friendly, differ mainly in lightness)
arm_pal <- c("Control" = "#a3c14a", "Fiber" = "#2c5e2e")

ae_labels <- c(
  "PPDIOAnygrade"   = "Any Grade\nOverall",
  "PPDIOG34"        = "Grade 3-4\nOverall",
  "AnyGrGIHep_TRAE" = "Any Grade\nGI/Hepato",
  "Gr34GIHep_TRAE"  = "Grade 3-4\nGI/Hepato",
  "AnyGrSkin_TRAE"  = "Any Grade\nDermatology",
  "Gr34Skin_TRAE"   = "Grade 3-4\nDermatology",
  "AnyGrMSK_TRAE"   = "Any Grade\nMusculoskeletal",
  "Gr34MSK_TRAE"    = "Grade 3-4\nMusculoskeletal",
  "AnyGrEndo_TRAE"  = "Any Grade\nEndocrinology",
  "Gr34Endo_TRAE"   = "Grade 3-4\nEndocrinology"
)
ae_vars <- names(ae_labels)


################################################################################
# 1. Load and prepare data
################################################################################

to_binary <- function(x) {
  # 1/Yes/Y/TRUE -> 1; 0/No/N/FALSE -> 0; blanks and "NA" text -> NA
  x <- tolower(str_trim(as.character(x)))
  case_when(
    x %in% c("1", "yes", "y", "true", "t") ~ 1,
    x %in% c("0", "no", "n", "false", "f") ~ 0,
    TRUE ~ NA_real_
  )
}

data <- read_excel(input_file) %>%
  transmute(
    AE_available_1 = to_binary(AE_available_1),
    Arm = factor(
      case_when(
        str_trim(as.character(Arm)) %in% c("1", "C", "Control") ~ "Control",
        str_trim(as.character(Arm)) %in% c("2", "F", "Fiber") ~ "Fiber"
      ),
      levels = c("Control", "Fiber")
    ),
    across(all_of(ae_vars), to_binary)
  ) %>%
  filter(AE_available_1 == 1, !is.na(Arm))

arm_counts <- table(data$Arm)
print(arm_counts)

data_long <- data %>%
  pivot_longer(all_of(ae_vars), names_to = "Measure", values_to = "event") %>%
  mutate(Measure = factor(Measure, levels = ae_vars))


################################################################################
# 2. Percentages with bootstrap 95% CIs
################################################################################

bootstrap_ci <- function(x, n_boot = 10000, ci = 0.95) {
  x <- x[!is.na(x)]
  boot_means <- replicate(n_boot, mean(sample(x, length(x), replace = TRUE)))
  quantile(boot_means, probs = c((1 - ci) / 2, 1 - (1 - ci) / 2), names = FALSE)
}

ae_summary <- data_long %>%
  group_by(Arm, Measure) %>%
  summarise(
    events = sum(event == 1, na.rm = TRUE),
    percentage = 100 * mean(event, na.rm = TRUE),
    lower = 100 * bootstrap_ci(event, n_boot)[1],
    upper = 100 * bootstrap_ci(event, n_boot)[2],
    .groups = "drop"
  ) %>%
  mutate(percent_label = paste0(round(percentage, 1), "%"))

# Keep only endpoints where both arms have at least 1 event
plot_measures <- ae_summary %>%
  group_by(Measure) %>%
  summarise(min_events = min(events), .groups = "drop") %>%
  filter(min_events > 0) %>%
  pull(Measure) %>%
  as.character()

ae_summary_plot <- filter(ae_summary, as.character(Measure) %in% plot_measures)


################################################################################
# 3. Fisher exact tests: Control vs Fiber within each endpoint
################################################################################

format_p <- function(p) if (p < 0.001) "<0.001" else sprintf("%.3f", p)

pval_data <- lapply(plot_measures, function(m) {
  dat_m <- filter(data_long, Measure == m, !is.na(event))
  p <- fisher.test(table(dat_m$Arm, dat_m$event))$p.value
  data.frame(Measure = m, p_label = paste0("p = ", format_p(p)))
}) %>%
  bind_rows() %>%
  mutate(Measure = factor(Measure, levels = ae_vars))

plot_y_limit <- max(
  115,
  ceiling((max(ae_summary_plot$upper, ae_summary_plot$percentage) + 20) / 10) * 10
)

pval_data <- ae_summary_plot %>%
  group_by(Measure) %>%
  summarise(y_pos = max(upper, percentage) + 8, .groups = "drop") %>%
  left_join(pval_data, by = "Measure") %>%
  mutate(y_pos = pmin(y_pos, plot_y_limit - 5))


################################################################################
# 4. Plot
################################################################################

plot_detailed_ae <- ggplot(ae_summary_plot, aes(x = Measure, y = percentage, fill = Arm)) +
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
    fontface = "bold"
  ) +
  scale_fill_manual(
    name = "",
    values = arm_pal,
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
  labs(x = "", y = "Adverse events (%)") +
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
# 5. Save figure (uncomment) and session information
################################################################################

output_dir <- "output"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# ggsave(file.path(output_dir, "detailed_adverse_events_by_arm_with_pvalues.pdf"), plot_detailed_ae, width = 12, height = 6.5)

writeLines(capture.output(sessionInfo()),
           file.path(output_dir, "LTAE_detailed_LTFU_session_info.txt"))