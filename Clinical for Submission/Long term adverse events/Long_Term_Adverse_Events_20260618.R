
rm(list=ls())

library(readxl)
library(dplyr)
library(ggplot2)
library(tidyverse)

#Function for calculating bootstrap confidence intervals
bootstrap_ci <- function(x, n_boot = 1000, ci = 0.95) {
  boot_means <- replicate(n_boot, mean(sample(x, replace = TRUE)))
  alpha <- (1 - ci) / 2
  lower <- quantile(boot_means, probs = alpha)
  upper <- quantile(boot_means, probs = 1 - alpha)
  c(lower, upper)
}

#Load the data
Clinical_Data_revisedforNMsumission <- read_excel("Clinical_MetaData_revisedforNMsumission_submitted.xlsx")
data<- Clinical_Data_revisedforNMsumission


# Compute summary statistics with bootstrapped CIs per ArmC1F2
data_summary_boot <- data %>%
  group_by(Arm) %>%
  summarise(
    total = n(),
    ones_AnyGrade = sum( `AnyGradeIRAE_LTFU` == 1),
    ones_G34 = sum(`Gr34IRAE_LTFU` == 1),
    
    # Compute proportions based on raw binary outcomes (0/1)
    proportion_AnyGrade = ones_AnyGrade / total,
    proportion_G34 = ones_G34 / total,
    
    # Bootstrapped CIs (the function returns the lower and upper proportions)
    CI_AnyGrade = list(bootstrap_ci(`AnyGradeIRAE_LTFU` == 1)),
    CI_G34 = list(bootstrap_ci(`Gr34IRAE_LTFU` == 1)),
    
  ) %>%
  mutate(
    # Convert proportions to percentages
    percentage_AnyGrade = 100 * proportion_AnyGrade,
    percentage_G34 = 100 * proportion_G34,
    
    # Extract bootstrapped CIs and convert to percentages
    lower_AnyGrade = 100 * sapply(CI_AnyGrade, function(x) x[1]),
    upper_AnyGrade = 100 * sapply(CI_AnyGrade, function(x) x[2]),
    
    lower_G34 = 100 * sapply(CI_G34, function(x) x[1]),
    upper_G34 = 100 * sapply(CI_G34, function(x) x[2]),
    
    Arm = factor(Arm)
  )

# Pivot the data_summary_boot from wide to long format
data_long <- data_summary_boot %>%
  pivot_longer(
    cols = c(percentage_AnyGrade, percentage_G34, lower_AnyGrade, lower_G34, upper_AnyGrade, upper_G34),
    names_to = c(".value", "Measure"),
    names_sep = "_"
  )

# Create grouped bar plots by Arm with error bars and text labels
pp<-ggplot(data_long, aes(x = Arm, y = percentage, fill = Measure)) +
  geom_bar(stat = "identity", width = 0.4, position = position_dodge(width = 0.5)) +
  geom_errorbar(aes(ymin = lower, ymax = upper),
                width = 0.2,
                position = position_dodge(width = 0.5)) +
  geom_text(aes(label = paste0(round(percentage, 1), "%")),
            position = position_dodge(width = 0.5),
            vjust = -0.5) +
  scale_fill_manual(name = "", 
                    values = c("AnyGrade" = "dodgerblue", "G34" = "firebrick"),
                    labels = c("Any Grade", "Grade 3-4")) +
  labs(x = "",
       y = "irAEs (%)",
       title = "") +
  scale_x_discrete(labels = c("C" = "Control(20 g/d)\n(n = 15)",
                              "F" = "High fiber(30-50 g/d)\n(n = 28)")) +
  theme_minimal() +
  theme(axis.text = element_text(size = 12, face = "bold"),
        legend.text = element_text(size = 12, face = "bold"),
        axis.title.y = element_text(size = 12, face = "bold"))

#Print the plot
print(pp)

#Get the p-values
#Test for the differences in proportions of anygrade and Grade 3-4 between arms
ppp<-ggplot(data_long, aes(x = Measure, y = percentage, fill = Arm)) +
  geom_bar(stat = "identity", width = 0.4, position = position_dodge(width = 0.5)) +
  geom_errorbar(aes(ymin = lower, ymax = upper),
                width = 0.2,
                position = position_dodge(width = 0.5)) +
  geom_text(aes(label = paste0(round(percentage, 1), "%")),
            position = position_dodge(width = 0.5),
            vjust = -0.5) +
  scale_fill_manual(name = "", 
                    values = c("C" = "lightgreen", "F" = "darkgreen"),
                    labels = c("Control(20 g/d)", "High fiber(30-50 g/d)")) +
  labs(x = "",
       y = "irAEs (%)",
       title = "") +
  scale_x_discrete(labels = c("AnyGrade" = "Any Grade",
                              "G34" = "Grade 3-4")) +
  theme_minimal() +
  theme(axis.text = element_text(size = 12, face = "bold"),
        legend.text = element_text(size = 12, face = "bold"),
        axis.title.y = element_text(size = 12, face = "bold"))


data_summary_AnyGrade <- data %>%
  filter(`AnyGradeIRAE_LTFU` == 1) %>%
  group_by(Arm) %>%
  summarise(count = n())


data_summary_G34 <- data %>%
  filter(`Gr34IRAE_LTFU` == 1) %>%
  group_by(Arm) %>%
  summarise(count = n())

prop_value_AnyGrade = prop.test(x = c(data_summary_AnyGrade$count[1],data_summary_AnyGrade$count[2]),
                                n = c(sum(data_summary_AnyGrade$count),sum(data_summary_AnyGrade$count)))
prop_value_AnyGrade$p.value
prop_value_G34 = prop.test(x = c(data_summary_G34$count[1], data_summary_G34$count[2]),
                           n = c(sum(data_summary_G34$count), sum(data_summary_G34$count)))
prop_value_G34$p.value
pval_data <- data.frame(
  Arm     = c("AnyGrade", "G34"),        # match the x-axis categories
  y_pos   = c(108, 75),          # some y-values above the tallest bar in each Arm
  p_value = c(prop_value_AnyGrade$p.value,prop_value_G34$p.value)     # your p-values
)
#Plot
ppp + 
  geom_text(
    data = pval_data,
    aes(x = Arm, y = y_pos, label = paste0("p = ", round(p_value, 3))),
    size = 4,
    fontface = "bold",
    color = "black",
    inherit.aes = FALSE  # <-- Important
  )

# Plot only Grade 3-4
ppp_G34 <- ggplot(
  data_long %>% filter(Measure == "G34"),
  aes(x = Measure, y = percentage, fill = Arm)
) +
  geom_bar(stat = "identity",
           width = 0.4,
           position = position_dodge(width = 0.5)) +
  geom_errorbar(aes(ymin = lower, ymax = upper),
                width = 0.2,
                position = position_dodge(width = 0.5)) +
  geom_text(aes(label = paste0(round(percentage, 1), "%")),
            position = position_dodge(width = 0.5),
            vjust = -0.5) +
  scale_fill_manual(name = "",
                    values = c("C" = "lightgreen", "F" = "darkgreen"),
                    labels = c("Control(20 g/d)", "High fiber(30-50 g/d)")) +
  scale_y_continuous(limits = c(0, 100)) + 
  labs(x = "",
       y = "Grade 3-4 irAEs (%)",
       title = "") +
  scale_x_discrete(labels = c("G34" = "Grade 3-4")) +
  theme_minimal() +
  theme(axis.text = element_text(size = 12, face = "bold"),
        legend.text = element_text(size = 12, face = "bold"),
        axis.title.y = element_text(size = 12, face = "bold")) +
  geom_text(
    data = pval_data %>% filter(Arm == "G34"),
    aes(x = Arm, y = y_pos,
        label = paste0("p = ", round(p_value, 3))),
    size = 4,
    fontface = "bold",
    color = "black",
    inherit.aes = FALSE
  )

ppp_G34

