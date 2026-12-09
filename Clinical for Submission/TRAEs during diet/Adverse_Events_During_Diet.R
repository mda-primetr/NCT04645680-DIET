rm(list=ls())
library(readxl)
library(dplyr)
library(ggplot2)

#Read the data
X7_DetailedAEs <- read_excel("Clinical_MetaData_revisedforNMsumission_submitted.xlsx")

data<- X7_DetailedAEs%>%
  filter(AE_available_1 == 1)
#There should be 27 patients in the fiber arm and 13 patients in the control arm
table(data$ArmC1F2) # ArmC1F2: Control=1; fiber=2
#Anygrade All: Column CT (PPDIOAnygrade): adverse event Yes=1 No=0

# Summarize data and compute confidence intervals for proportions
data_summary <- data %>%
  group_by(ArmC1F2) %>%
  summarise(
    total = n(),
    ones_PPDIOAnygrade = sum(PPDIOAnygrade == 1),
    ones_AnyGI = sum(AnyGI == 1),
    ones_G34GI = sum(G34GI == 1),
    ones_AnySkin = sum(AnySkin == 1),
    ones_G34Skin = sum(G34Skin == 1),
    ones_AnyMSK = sum(AnyMSK == 1),
    ones_G34MSK = sum(G34MSK == 1),
    ones_AnyEndo = sum(AnyEndo == 1),
    ones_G34Endo = sum(data$G34Endo == 1)
  ) %>%
  mutate(
    proportion_PPDIOAnygrade = ones_PPDIOAnygrade / total,
    proportion_AnyGI = ones_AnyGI / total,
    proportion_G34GI = ones_G34GI / total,
    proportion_AnySkin = ones_AnySkin / total,
    proportion_G34Skin = ones_G34Skin / total,
    proportion_AnyMSK = ones_AnyMSK / total,
    proportion_G34MSK = ones_G34MSK / total,
    proportion_AnyEndo = ones_AnyEndo / total,
    proportion_G34Endo = ones_G34Endo / total,
    
    percentage_PPDIOAnygrade = 100 * proportion_PPDIOAnygrade,
    percentage_AnyGI = 100 * proportion_AnyGI,
    percentage_G34GI = 100 * proportion_G34GI,
    percentage_AnySkin = 100 * proportion_AnySkin,
    percentage_G34Skin = 100 * proportion_G34Skin,
    percentage_AnyMSK = 100 * proportion_AnyMSK,
    percentage_G34MSK = 100 * proportion_G34MSK,
    percentage_AnyEndo = 100 * proportion_AnyEndo,
    percentage_G34Endo = 100 * proportion_G34Endo,
    
    se_PPDIOAnygrade = sqrt((proportion_PPDIOAnygrade * (1 - proportion_PPDIOAnygrade)) / total),
    se_AnyGI = sqrt((proportion_AnyGI * (1 - proportion_AnyGI)) / total),
    se_G34GI = sqrt((proportion_G34GI * (1 - proportion_G34GI)) / total),
    se_AnySkin = sqrt((proportion_AnySkin * (1 - proportion_AnySkin)) / total),
    se_G34Skin = sqrt((proportion_G34Skin * (1 - proportion_G34Skin)) / total),
    se_AnyMSK = sqrt((proportion_AnyMSK * (1 - proportion_AnyMSK)) / total),
    se_G34MSK = sqrt((proportion_G34MSK * (1 - proportion_G34MSK)) / total),
    se_AnyEndo = sqrt((proportion_AnyEndo * (1 - proportion_AnyEndo)) / total),
    se_G34Endo = sqrt((proportion_G34Endo * (1 - proportion_G34Endo)) / total),
    
    lower_PPDIOAnygrade = 100 * (proportion_PPDIOAnygrade - 1.96 * se_PPDIOAnygrade),
    lower_AnyGI = 100 * (proportion_AnyGI - 1.96 * se_AnyGI),
    lower_G34GI = 100 * (proportion_G34GI - 1.96 * se_G34GI),
    lower_AnySkin = 100 * (proportion_AnySkin - 1.96 * se_AnySkin),
    lower_G34Skin = 100 * (proportion_G34Skin - 1.96 * se_G34Skin),
    lower_AnyMSK = 100 * (proportion_AnyMSK - 1.96 * se_AnyMSK),
    lower_G34MSK = 100 * (proportion_G34MSK - 1.96 * se_G34MSK),
    lower_AnyEndo = 100 * (proportion_AnyEndo - 1.96 * se_AnyEndo),
    lower_G34Endo = 100 * (proportion_G34Endo - 1.96 * se_G34Endo),
    
    upper_PPDIOAnygrade = 100 * (proportion_PPDIOAnygrade + 1.96 * se_PPDIOAnygrade),
    upper_AnyGI = 100 * (proportion_AnyGI + 1.96 * se_AnyGI),
    upper_G34GI = 100 * (proportion_G34GI + 1.96 * se_G34GI),
    upper_AnySkin = 100 * (proportion_AnySkin + 1.96 * se_AnySkin),
    upper_G34Skin = 100 * (proportion_G34Skin + 1.96 * se_G34Skin),
    upper_AnyMSK = 100 * (proportion_AnyMSK + 1.96 * se_AnyMSK),
    upper_G34MSK = 100 * (proportion_G34MSK + 1.96 * se_G34MSK),
    upper_AnyEndo = 100 * (proportion_AnyEndo + 1.96 * se_AnyEndo),
    upper_G34Endo = 100 * (proportion_G34Endo + 1.96 * se_G34Endo),
    
    ArmC1F2 = factor(ArmC1F2)
  )


set.seed(123)  # For reproducibility

# Function to compute bootstrapped CI for a binary vector
bootstrap_ci <- function(x, n_boot = 1000, ci = 0.95) {
  boot_means <- replicate(n_boot, mean(sample(x, replace = TRUE)))
  alpha <- (1 - ci) / 2
  lower <- quantile(boot_means, probs = alpha)
  upper <- quantile(boot_means, probs = 1 - alpha)
  c(lower, upper)
}

# Compute summary statistics with bootstrapped CIs per ArmC1F2
data_summary_boot <- data %>%
  group_by(ArmC1F2) %>%
  summarise(
    total = n(),
    ones_PPDIOAnygrade = sum(PPDIOAnygrade == 1),
    ones_PPDIOG34 = sum(PPDIOG34 == 1),
    ones_AnyGI = sum(AnyGI == 1),
    ones_G34GI = sum(G34GI == 1),
    ones_AnySkin = sum(AnySkin == 1),
    ones_G34Skin = sum(G34Skin == 1),
    ones_AnyMSK = sum(AnyMSK == 1),
    ones_G34MSK = sum(G34MSK == 1),
    ones_AnyEndo = sum(AnyEndo == 1),
    ones_G34Endo = sum(data$G34Endo == 1),
    
    # Compute proportions based on raw binary outcomes (0/1)
    proportion_PPDIOAnygrade = ones_PPDIOAnygrade / total,
    proportion_PPDIOG34 = ones_PPDIOG34 / total,
    proportion_AnyGI = ones_AnyGI / total,
    proportion_G34GI = ones_G34GI / total,
    proportion_AnySkin = ones_AnySkin / total,
    proportion_G34Skin = ones_G34Skin / total,
    proportion_AnyMSK = ones_AnyMSK / total,
    proportion_G34MSK = ones_G34MSK / total,
    proportion_AnyEndo = ones_AnyEndo / total,
    proportion_G34Endo = ones_G34Endo / total,
    
    # Bootstrapped CIs (the function returns the lower and upper proportions)
    CI_PPDIOAnygrade = list(bootstrap_ci(PPDIOAnygrade == 1)),
    CI_PPDIOG34 = list(bootstrap_ci(PPDIOG34 == 1)),
    CI_AnyGI = list(bootstrap_ci(AnyGI == 1)),
    CI_G34GI = list(bootstrap_ci(G34GI == 1)),
    CI_AnySkin = list(bootstrap_ci(AnySkin == 1)),
    CI_G34Skin = list(bootstrap_ci(G34Skin == 1)),
    CI_AnyMSK = list(bootstrap_ci(AnyMSK == 1)),
    CI_G34MSK = list(bootstrap_ci(G34MSK == 1)),
    CI_AnyEndo = list(bootstrap_ci(AnyEndo == 1)),
    CI_G34Endo = list(bootstrap_ci(G34Endo == 1))
  ) %>%
  mutate(
    # Convert proportions to percentages
    percentage_PPDIOAnygrade = 100 * proportion_PPDIOAnygrade,
    percentage_PPDIOG34 = 100 * proportion_PPDIOG34,
    percentage_AnyGI = 100 * proportion_AnyGI,
    percentage_G34GI = 100 * proportion_G34GI,
    percentage_AnySkin = 100 * proportion_AnySkin,
    percentage_G34Skin = 100 * proportion_G34Skin,
    percentage_AnyMSK = 100 * proportion_AnyMSK,
    percentage_G34MSK = 100 * proportion_G34MSK,
    percentage_AnyEndo = 100 * proportion_AnyEndo,
    percentage_G34Endo = 100 * proportion_G34Endo,
    
    # Extract bootstrapped CIs and convert to percentages
    lower_PPDIOAnygrade = 100 * sapply(CI_PPDIOAnygrade, function(x) x[1]),
    upper_PPDIOAnygrade = 100 * sapply(CI_PPDIOAnygrade, function(x) x[2]),
    
    lower_PPDIOG34 = 100 * sapply(CI_PPDIOG34, function(x) x[1]),
    upper_PPDIOG34 = 100 * sapply(CI_PPDIOG34, function(x) x[2]),
    
    lower_AnyGI = 100 * sapply(CI_AnyGI, function(x) x[1]),
    upper_AnyGI = 100 * sapply(CI_AnyGI, function(x) x[2]),
    
    lower_G34GI = 100 * sapply(CI_G34GI, function(x) x[1]),
    upper_G34GI = 100 * sapply(CI_G34GI, function(x) x[2]),
    
    lower_AnySkin = 100 * sapply(CI_AnySkin, function(x) x[1]),
    upper_AnySkin = 100 * sapply(CI_AnySkin, function(x) x[2]),
    
    lower_G34Skin = 100 * sapply(CI_G34Skin, function(x) x[1]),
    upper_G34Skin = 100 * sapply(CI_G34Skin, function(x) x[2]),
    
    lower_AnyMSK = 100 * sapply(CI_AnyMSK, function(x) x[1]),
    upper_AnyMSK = 100 * sapply(CI_AnyMSK, function(x) x[2]),
    
    lower_G34MSK = 100 * sapply(CI_G34MSK, function(x) x[1]),
    upper_G34MSK = 100 * sapply(CI_G34MSK, function(x) x[2]),
    
    lower_AnyEndo = 100 * sapply(CI_AnyEndo, function(x) x[1]),
    upper_AnyEndo = 100 * sapply(CI_AnyEndo, function(x) x[2]),
    
    lower_G34Endo = 100 * sapply(CI_G34Endo, function(x) x[1]),
    upper_G34Endo = 100 * sapply(CI_G34Endo, function(x) x[2]),
    
    ArmC1F2 = factor(ArmC1F2)
  )



# Pivot the summary data from wide to long format
data_long <- data_summary_boot %>%
  pivot_longer(
    cols = c(starts_with("percentage_"), starts_with("lower_"), starts_with("upper_")),
    names_to = c(".value", "Measure"),
    names_sep = "_"
  ) %>%
  # Set the order of measures 
  mutate(Measure = factor(Measure, levels = c("PPDIOAnygrade","PPDIOG34", "AnyGI", "G34GI", 
                                              "AnySkin", "G34Skin", "AnyMSK", 
                                              "G34MSK", "AnyEndo", "G34Endo")))

# Plot with two bars for each measure (one per ArmC1F2)
ggplot(data_long, aes(x = Measure, y = percentage, fill = ArmC1F2)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.9)) +
  geom_errorbar(aes(ymin = lower, ymax = upper),
                width = 0.2,
                position = position_dodge(width = 0.9)) +
  geom_text(aes(label = paste0(round(percentage, 1), "%")),
            position = position_dodge(width = 0.9),
            vjust = -0.5) +
  scale_fill_manual(values = c("2" = "darkgreen", "1" = "lightgreen")) +
  labs(
    x = "",
    y = "",
    title = ""
  ) +
  scale_x_discrete(labels = c("PPDIOAnygrade" = "Any Grade",
                              "PPDIOG34" = "Grade 3-4",
                              "AnyGI" = "Any Grade GI/ Hepato", 
                              "G34GI" = "Grade 3-4", 
                              "AnySkin" = "Any Grade Dermatology", 
                              "G34Skin" = " Grade 3-4", 
                              "AnyMSK" = "Any Grade Musculoskeletal", 
                              "G34MSK" = "Grade 3-4", 
                              "AnyEndo" = "Any Grade Endocrinology",
                              "G34Endo" = "Grade 3-4"))+
  theme_minimal() + theme(legend.position = "none",
                          axis.text.x = element_text(size = 10),
                          axis.text.y = element_text(size = 10))


########################################################################################################

# Testing between groups for measures
library(dplyr)
library(purrr)

measures <- c("PPDIOAnygrade", "PPDIOG34", "AnyGI", "G34GI", 
              "AnySkin", "G34Skin", "AnyMSK", "G34MSK", "AnyEndo")

test_results <- list()

for(m in measures) {
  count_col <- paste0("ones_", m)
  
  # Ensure data is arranged by ArmC1F2 so that the first row corresponds to one group and second to the other.
  df <- data_summary_boot %>%
    arrange(ArmC1F2)
  
  counts <- df[[count_col]]
  totals <- df$total
  
  # Build a 2x2 table: rows = groups, columns = events and non-events
  table_mat <- matrix(c(counts[1], totals[1] - counts[1],
                        counts[2], totals[2] - counts[2]),
                      nrow = 2, byrow = TRUE)
  
  # Run Fisher's exact test
  fisher_test <- fisher.test(table_mat)
  
  # Store the test result
  test_results[[m]] <- fisher_test
}

##########################################################################################

