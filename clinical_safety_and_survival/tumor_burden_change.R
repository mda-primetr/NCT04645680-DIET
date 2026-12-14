library(readxl)
library(dplyr)
library(ggplot2)
clin <- read_excel("Clinical_MetaData_revisedforNMsumission_submitted.xlsx",
                   sheet = "Full Clinical Data",
                   na = "NA")

df <- clin %>%
  filter(Cohort != "Adjuvant") %>%
  mutate(
    Arm    = factor(Arm, levels = c("F", "C"), labels = c("High fiber", "Control")),
    Cohort = factor(Cohort)
  ) %>%
  rename(tumor_burden_change = ChangeTumorBurden_percent) %>%
  dplyr::select(On_Study_ID, Arm, Cohort, tumor_burden_change) %>%
  mutate(tumor_burden_change = as.numeric(tumor_burden_change)) %>%
  filter(!is.na(tumor_burden_change)) %>%
  arrange(Cohort, desc(tumor_burden_change)) %>%
  mutate(bar_id = factor(row_number()))

arm_pal <- c("Control" = "#a3c14a", "High fiber" = "#2c5e2e")

waterfall_df <- df %>%
  mutate(tumor_burden_change = as.numeric(tumor_burden_change)) %>%
  filter(!is.na(tumor_burden_change)) %>%
  arrange(Cohort, desc(tumor_burden_change)) %>%
  mutate(bar_id = factor(row_number())) %>%
  mutate(tumor_burden_change = ifelse(tumor_burden_change == 400, 100, tumor_burden_change)) # Cut off value of 400 at 100 for plot. This will be annotated

p_waterfall <- ggplot(waterfall_df, aes(x = bar_id, y = tumor_burden_change, fill = Arm)) +
  geom_col(width = 0.8) +
  geom_hline(yintercept = 0, linewidth = 0.3) +
  geom_hline(yintercept = c(20, -30), linetype = "dotted", linewidth = 0.6) +
  facet_grid(~ Cohort, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = arm_pal) +
  scale_y_continuous(labels = function(x) paste0(x, "%"),
                     breaks = seq(-100, 100, by = 10)) +
  coord_cartesian(ylim = c(-100, 100)) +
  labs(x = "Samples", y = "Change in tumor burden", fill = "Arm") +
  theme_classic(base_size = 12) +
  theme(
    axis.text.x  = element_blank(),
    axis.ticks.x = element_blank()
  )
  

p_waterfall


ggsave("output/tumor_burden_waterfall_plot.pdf",
       p_waterfall,
       height = 3.3, 
       width = 7.2,
       dpi = 400)


