################################################################################
# Long-term irAEs by AE grade: Control vs High fiber
#
# Input columns: Arm (C/F), AnyGradeIRAE_LTFU (0/1), Gr34IRAE_LTFU (0/1)
# Output: bar plot clustered by AE grade (fill = Arm), bootstrap 95% CI bars,
#         Fisher exact p-values comparing Control vs Fiber within each grade.
################################################################################

library(readxl)
library(dplyr)
library(tidyr)
library(ggplot2)

input_file <- "Clinical_MetaData_revisedforNMsumission_submitted.xlsx"

set.seed(12345)
n_boot <- 10000

# Arm palette (color-blind friendly, differ mainly in lightness)
arm_pal <- c("Control" = "#a3c14a", "Fiber" = "#2c5e2e")


################################################################################
# 1. Load and prepare data
################################################################################

data <- read_excel(input_file) %>%
  transmute(
    Arm = factor(recode(trimws(as.character(Arm)), "C" = "Control", "F" = "Fiber"),
                 levels = c("Control", "Fiber")),
    AnyGrade = as.numeric(AnyGradeIRAE_LTFU),
    G34 = as.numeric(Gr34IRAE_LTFU)
  ) %>%
  filter(!is.na(Arm))

arm_counts <- table(data$Arm)
print(arm_counts)

data_long <- data %>%
  pivot_longer(c(AnyGrade, G34), names_to = "Measure", values_to = "event") %>%
  mutate(Measure = factor(Measure, levels = c("AnyGrade", "G34")))


################################################################################
# 2. Percentages with bootstrap 95% CIs
################################################################################

bootstrap_ci <- function(x, n_boot = 10000, ci = 0.95) {
  x <- x[!is.na(x)]
  boot_means <- replicate(n_boot, mean(sample(x, length(x), replace = TRUE)))
  quantile(boot_means, probs = c((1 - ci) / 2, 1 - (1 - ci) / 2), names = FALSE)
}

data_summary <- data_long %>%
  group_by(Arm, Measure) %>%
  summarise(
    percentage = 100 * mean(event, na.rm = TRUE),
    lower = 100 * bootstrap_ci(event, n_boot)[1],
    upper = 100 * bootstrap_ci(event, n_boot)[2],
    .groups = "drop"
  ) %>%
  mutate(percent_label = paste0(round(percentage, 1), "%"))

print(data_summary)


################################################################################
# 3. Fisher exact tests: Control vs Fiber within each AE grade
################################################################################

format_p <- function(p) if (p < 0.001) "<0.001" else sprintf("%.3f", p)

pval_data <- lapply(levels(data_long$Measure), function(m) {
  dat_m <- filter(data_long, Measure == m, !is.na(event))
  p <- fisher.test(table(dat_m$Arm, dat_m$event))$p.value
  data.frame(Measure = m, p_label = paste0("p = ", format_p(p)))
}) %>%
  bind_rows() %>%
  mutate(Measure = factor(Measure, levels = c("AnyGrade", "G34")))

print(pval_data)

plot_y_limit <- max(
  115,
  ceiling((max(data_summary$upper, data_summary$percentage) + 20) / 10) * 10
)

pval_data <- data_summary %>%
  group_by(Measure) %>%
  summarise(y_pos = max(upper, percentage) + 8, .groups = "drop") %>%
  left_join(pval_data, by = "Measure") %>%
  mutate(y_pos = pmin(y_pos, plot_y_limit - 5))


################################################################################
# 4. Plot
################################################################################

plot_by_grade <- ggplot(data_summary, aes(x = Measure, y = percentage, fill = Arm)) +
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
    data = pval_data,
    aes(x = Measure, y = y_pos, label = p_label),
    inherit.aes = FALSE,
    size = 4,
    fontface = "bold"
  ) +
  scale_fill_manual(
    name = "",
    values = arm_pal,
    labels = c("Control (20 g/d)", "High fiber (30-50 g/d)")
  ) +
  scale_x_discrete(labels = c("AnyGrade" = "Any Grade", "G34" = "Grade 3-4")) +
  scale_y_continuous(
    limits = c(0, plot_y_limit),
    breaks = seq(0, 100, by = 20),
    expand = expansion(mult = c(0, 0.05))
  ) +
  labs(x = "", y = "irAEs (%)") +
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
# 5. Save figure (uncomment) and session information
################################################################################

output_dir <- "output"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# ggsave(file.path(output_dir, "long_term_adverse_events.pdf"), plot_by_grade, width = 8, height = 6)

writeLines(capture.output(sessionInfo()),
           file.path(output_dir, "LTAE_session_info.txt"))