
rm(list=ls())

#Load required libraries
library(survival)
library(survminer)
library(dplyr)
library(coxphf)

#Load long term follow up dataset
DIET2_0_Meta_Clinical_02202025_11_28_25 <- read_excel("Clinical_MetaData_revisedforNMsumission_submitted.xlsx")
data <-DIET2_0_Meta_Clinical_02202025_11_28_25

#Event free survival
subset_data_EFS <- data[data$Cohort == "Neoadjuvant" & data$IIT_Include1_Exclude2 == 1, ]
subset_data_EFS_clean <- subset_data_EFS[rowSums(is.na(subset_data_EFS)) < ncol(subset_data_EFS), ]
View(subset_data_EFS_clean)

#Recode Arm variable
Arm <- subset_data_EFS_clean$Arm
rename_Arm<- c("F" = "HF", "C" = "IC")
Arm <- recode(Arm, !!!rename_Arm)
Arm <- factor(Arm, levels = c("IC", "HF"))

#Create survival object
time <- subset_data_EFS_clean$`PFS_EFS_RFS_months (cut off 11/28/25)`
status<-subset_data_EFS_clean$'Event_ProgressionOrRecurrence_Yes1No0 (cut off 11/28/25)'
data.EFS<- data.frame(time= time, status = status, Arm)

# Fit Kaplan-Meier model
km_fit_EFS <- survfit(Surv(time, status) ~ Arm, data = data.EFS)
summary(km_fit_EFS)$table[, c("median", "0.95LCL", "0.95UCL")]


# Plot the survival curve default
ggsurvplot(km_fit_EFS, data = data.EFS, 
           risk.table = TRUE, # Show number at risk
           pval = TRUE,       # Show p-value
           conf.int = TRUE,   # Confidence interval
           title = "Event-Free Survival Curve",
           xlab = "Time (Months)",
           ylab = "Event-Free Survival Probability")  


# Plot the survival curve
ggsurvplot(km_fit_EFS, data = data.EFS, 
           risk.table = TRUE, # Show number at risk
           pval = TRUE,       # Show p-value
           conf.int = TRUE,   # Confidence interval
           title = "Event-Free Survival Curve",
           xlab = "Time (Months)",
           ylab = "Event-Free Survival Probability",
           palette = c("#90EE90", "#008000"))  

#Get estimates for median follow up time
rev_km_fit_EFS <- survfit(Surv(time, 1 - status) ~ 1, data.EFS)  # Reverse KM
rev_km_fit_EFS

# Fit Cox Proportional Hazards Model with Firth Correction
cox_firth_EFS <- coxphf(Surv(time, status) ~ Arm, data = data.EFS)
#Get estimates of hazard ratios
summary(cox_firth_EFS)


#Landmark analysis for event free survival at 12 M

# Define the landmark time (in months)
landmark_time <- 12

#Created a binary outcome EFS.cat (EFS at 12 months as a Yes/No based on whether subject experienced event at time ≤ 12 months)
data.EFS<- data.EFS %>%
  mutate(EFS.cat = ifelse(time <= 12, "Yes", "No"))

#count sirviving at 12,
LM12EFStbl_c <- table(data.EFS$Arm, data.EFS$EFS.cat)
LM12EFStbl

#percent surviving at 12m 
LM12EFStbl_p <- prop.table(
  table(data.EFS$Arm, data.EFS$EFS.cat),
  margin = 1
) * 100

round(LM12EFStbl_p, 1)

#Assess whether the proportion of subjects who are event-free at 12 months is different between the treatment arms
fisher.test(table(data.EFS$Arm, data.EFS$EFS.cat), simulate.p.value = TRUE)

#Landmark analysis for event free survival at 24 M

# Define the landmark time (in months)
landmark_time2 <- 24

#Created a binary outcome EFS.cat (EFS at 24 months as a Yes/No based on whether subject experienced event at time ≤ 24 months)
data.EFS<- data.EFS %>%
  mutate(EFS.cat2 = ifelse(time <= 24, "Yes", "No"))

#count sirviving at 24,
LM24EFStbl_c <- table(data.EFS$Arm, data.EFS$EFS.cat2)
LM24EFStbl_c

#percent surviving at 24m 
LM24EFStbl_p <- prop.table(
  table(data.EFS$Arm, data.EFS$EFS.cat2),
  margin = 1
) * 100

round(LM24EFStbl_p, 1)

#Assess whether the proportion of subjects who are event-free at 24 months is different between the treatment arms
fisher.test(table(data.EFS$Arm, data.EFS$EFS.cat2), simulate.p.value = TRUE)



######################################################################################################################################

#Recurrence free survival
data<- DIET2_0_Meta_Clinical_02202025_11_28_25
data$IIT_Include1_Exclude2<-as.numeric(as.character(data$IIT_Include1_Exclude2))

subset_data_RFS <- data[data$Cohort == "Adjuvant" & data$IIT_Include1_Exclude2 == 1, ]
subset_data_RFS_clean <- subset_data_RFS[rowSums(is.na(subset_data_RFS)) < ncol(subset_data_RFS), ]

#Recode the Arm variable
Arm <- subset_data_RFS_clean$Arm
rename_Arm<- c("F" = "HF", "C" = "IC")
Arm <- recode(Arm, !!!rename_Arm)
Arm <- factor(Arm, levels = c("IC", "HF"))

#Create the survival object
time <- subset_data_RFS_clean$`PFS_EFS_RFS_months (cut off 11/28/25)`
status<-subset_data_RFS_clean$'Event_ProgressionOrRecurrence_Yes1No0 (cut off 11/28/25)'
data.RFS<- data.frame(time= time, status = status, Arm = Arm)

#Fit the K-M curve
km_fit_RFS <- survfit(Surv(time, status) ~ Arm, data = data.RFS)
summary(km_fit_RFS)$table[, c("median", "0.95LCL", "0.95UCL")]

# Plot the survival curve - Default 
ggsurvplot(km_fit_RFS, data = data.RFS, 
           risk.table = TRUE, # Show number at risk
           pval = TRUE,       # Show p-value
           conf.int = TRUE,   # Confidence interval
           title = "Recurrence-Free survival Curve",
           xlab = "Time (Months)",
           ylab = "Recurrence-Free Survival Probability",
)


# Plot the survival curve - Green
ggsurvplot(km_fit_RFS, data = data.RFS, 
           risk.table = TRUE, # Show number at risk
           pval = TRUE,       # Show p-value
           conf.int = TRUE,   # Confidence interval
           title = "Recurrence-Free Survival Curve",
           xlab = "Time (Months)",
           ylab = "Recurrence-Free Survival Probability",
           palette = c("#90EE90", "#008000"))


#estimate median follow up time
rev_km_fit_RFS <- survfit(Surv(time, 1 - status) ~ 1, data.RFS)  # Reverse KM
rev_km_fit_RFS

# Fit Firth Cox Proportional Hazards Model
cox_firth_RFS <- coxphf(Surv(time, status) ~ Arm, data = data.RFS)
#Get estimates of hazard ratios
summary(cox_firth_RFS)

#Landmark analysis for RFS at 12 M

# Define the landmark time (in months)
landmark_time <- 12

#Created a binary outcome RFS.cat (RFS at 12 months as a Yes/No based on whether subject experienced recurrence at time ≤ 12 months)
data.RFS<- data.RFS %>%
  mutate(RFS.cat = ifelse(time <= 12, "Yes", "No"))

#count surviving at 12,
LM12RFStbl_c <- table(data.RFS$Arm, data.RFS$RFS.cat)
LM12RFStbl_c

#percent surviving at 12m 
LM12RFStbl_p <- prop.table(
  table(data.RFS$Arm, data.RFS$RFS.cat),
  margin = 1
) * 100

round(LM12RFStbl_p, 1)

#Assess whether the proportion of subjects who are event-free at 12 months is different between the treatment arms
fisher.test(table(data.RFS$Arm, data.RFS$RFS.cat), simulate.p.value = TRUE)

#Landmark analysis for event free survival at 24 M

# Define the landmark time (in months)
landmark_time2 <- 24

#Created a binary outcome EFS.cat (EFS at 24 months as a Yes/No based on whether subject experienced event at time ≤ 24 months)
data.RFS<- data.RFS %>%
  mutate(RFS.cat2 = ifelse(time <= 24, "Yes", "No"))

#count surviving at 24,
LM24RFStbl_c <- table(data.RFS$Arm, data.RFS$RFS.cat2)
LM24RFStbl_c

#percent surviving at 24m 
LM24RFStbl_p <- prop.table(
  table(data.RFS$Arm, data.RFS$RFS.cat2),
  margin = 1
) * 100

round(LM24RFStbl_p, 1)

#Assess whether the proportion of subjects who are event-free at 24 months is different between the treatment arms
fisher.test(table(data.RFS$Arm, data.RFS$RFS.cat2), simulate.p.value = TRUE)


##########################################################################################################

#Progression free survival

data<- DIET2_0_Meta_Clinical_02202025_11_28_25
data$IIT_Include1_Exclude2<-as.numeric(as.character(data$IIT_Include1_Exclude2))

subset_data_PFS <- data[data$Cohort == "Melanoma Unresectable" & data$IIT_Include1_Exclude2 == 1, ]
subset_data_PFS_clean <- subset_data_PFS[rowSums(is.na(subset_data_PFS)) < ncol(subset_data_PFS), ]

#Recode the Arm variable
Arm <- subset_data_PFS_clean$Arm
rename_Arm<- c("F" = "HF", "C" = "IC")
Arm <- recode(Arm, !!!rename_Arm)
Arm <- factor(Arm, levels = c("IC", "HF"))

#Create the data frame and the survival object
time <- subset_data_PFS_clean$`PFS_EFS_RFS_months (cut off 11/28/25)`
status<-subset_data_PFS_clean$'Event_ProgressionOrRecurrence_Yes1No0 (cut off 11/28/25)'
data.PFS<- data.frame(time= time, status = status, Arm = Arm)

# Fit the K-M curve
km_fit_PFS <- survfit(Surv(time, status) ~ Arm, data = data.PFS)
summary(km_fit_PFS)$table[, c("median", "0.95LCL", "0.95UCL")]

# Plot the survival curve - default
ggsurvplot(km_fit_PFS, data = data.PFS, 
           risk.table = TRUE, # Show number at risk
           pval = TRUE,       # Show p-value
           conf.int = TRUE,   # Confidence interval
           title = "Progression-Free Survival Curve",
           xlab = "Time (Months)",
           ylab = "Progression-Free Survival Probability")

# Plot the survival curve - Green
ggsurvplot(km_fit_PFS, data = data.PFS, 
           risk.table = TRUE, # Show number at risk
           pval = TRUE,       # Show p-value
           conf.int = TRUE,   # Confidence interval
           title = "Progression-Free Survival Curve",
           xlab = "Time (Months)",
           ylab = "Progression-Free Survival Probability",
           palette = c("#90EE90", "#008000")
           )

#Get estimates of median follow up time
rev_km_fit_PFS <- survfit(Surv(time, 1 - status) ~ 1, data.PFS)  # Reverse KM
rev_km_fit_PFS

# Fit Cox Proportional Hazards Model with Firth correction
cox_firth_PFS <- coxphf(Surv(time, status) ~ Arm, data = data.PFS)
summary(cox_firth_PFS)

##Landmark analysis for PFS at 12 M

# Define the landmark time (in months)
landmark_time <- 12

#Created a binary outcome PFS.cat (PFS at 12 months as a Yes/No based on whether subject experienced recurrence at time ≤ 12 months)
data.PFS<- data.PFS %>%
  mutate(PFS.cat = ifelse(time <= 12, "Yes", "No"))

#count surviving at 12,
LM12PFStbl_c <- table(data.PFS$Arm, data.PFS$PFS.cat)
LM12PFStbl_c

#percent surviving at 12m 
LM12PFStbl_p <- prop.table(
  table(data.PFS$Arm, data.PFS$PFS.cat),
  margin = 1
) * 100

round(LM12PFStbl_p, 1)

#Assess whether the proportion of subjects who are event-free at 12 months is different between the treatment arms
fisher.test(table(data.PFS$Arm, data.PFS$PFS.cat), simulate.p.value = TRUE)

#Landmark analysis for progression free survival at 24 M

# Define the landmark time (in months)
landmark_time2 <- 24

#Created a binary outcome PFS.cat (PFS at 24 months as a Yes/No based on whether subject experienced event at time ≤ 24 months)
data.PFS<- data.PFS %>%
  mutate(PFS.cat2 = ifelse(time <= 24, "Yes", "No"))

#count surviving at 24,
LM24PFStbl_c <- table(data.PFS$Arm, data.PFS$PFS.cat2)
LM24PFStbl_c

#percent surviving at 24m 
LM24PFStbl_p <- prop.table(
  table(data.PFS$Arm, data.PFS$PFS.cat2),
  margin = 1
) * 100

round(LM24PFStbl_p, 1)

#Assess whether the proportion of subjects who are progression-free at 24 months is different between the treatment arms
fisher.test(table(data.PFS$Arm, data.PFS$PFS.cat2), simulate.p.value = TRUE)


#####################################################################################\
#Combined survivals EFS, PFS, DFS 
#Event free survival
subset_data_Allshort <- data[data$IIT_Include1_Exclude2 == 1, ]
subset_data_Allshort_clean <- subset_data_Allshort[rowSums(is.na(subset_data_Allshort)) < ncol(subset_data_Allshort), ]
View(subset_data_Allshort_clean)

#Recode Arm variable
Arm <- subset_data_Allshort_clean$Arm
rename_Arm<- c("F" = "HF", "C" = "IC")
Arm <- recode(Arm, !!!rename_Arm)
Arm <- factor(Arm, levels = c("IC", "HF"))

#Create survival object
time <- subset_data_Allshort_clean$`PFS_EFS_RFS_months (cut off 11/28/25)`
status<-subset_data_Allshort_clean$'Event_ProgressionOrRecurrence_Yes1No0 (cut off 11/28/25)'
data.Allshort<- data.frame(time= time, status = status, Arm)

# Fit Kaplan-Meier model
km_fit_Allshort <- survfit(Surv(time, status) ~ Arm, data = data.Allshort)
summary(km_fit_Allshort)$table[, c("median", "0.95LCL", "0.95UCL")]


# Plot the survival curve default
ggsurvplot(km_fit_Allshort, data = data.Allshort, 
           risk.table = TRUE, # Show number at risk
           pval = TRUE,       # Show p-value
           conf.int = TRUE,   # Confidence interval
           title = "EFS+PFS+DFS combined cohort",
           xlab = "Time (Months)",
           ylab = "EFS+PFS+DFS combined cohort")  


# Plot the survival curve
ggsurvplot(km_fit_Allshort, data = data.Allshort, 
           risk.table = TRUE, # Show number at risk
           pval = TRUE,       # Show p-value
           conf.int = TRUE,   # Confidence interval
           title = "EFS+PFS+DFS combined cohort",
           xlab = "Time (Months)",
           ylab = "EFS+PFS+DFS combined cohort",
           palette = c("#90EE90", "#008000"))  

# Fit Cox Proportional Hazards Model with Firth Correction
cox_firth_Allshort <- coxphf(Surv(time, status) ~ Arm, data = data.Allshort)

#Get estimates of hazard ratios
summary(cox_firth_Allshort)

#Landmark analysis for event free survival

# Define the landmark time (in months)
landmark_time <- 12

#Created a binary outcome EFS.cat (EFS at 12 months as a Yes/No based on whether subject experienced event at time ≤ 12 months)
data.Allshort<- data.Allshort %>%
  mutate(Allshort.cat = ifelse(time <= 12, "Yes", "No"))

#Assess whether the proportion of subjects who are event-free at 12 months is different between the treatment arms
fisher.test(table(data.Allshort$Arm, data.Allshort$Allshort.cat), simulate.p.value = TRUE)

#Overall survival in all cohort
#Event free survival
subset_data_OS <- data[data$IIT_Include1_Exclude2 == 1, ]
subset_data_OS_clean <- subset_data_OS[rowSums(is.na(subset_data_OS)) < ncol(subset_data_OS), ]
View(subset_data_OS_clean)

#Recode Arm variable
Arm <- subset_data_OS_clean$Arm
rename_Arm<- c("F" = "HF", "C" = "IC")
Arm <- recode(Arm, !!!rename_Arm)
Arm <- factor(Arm, levels = c("IC", "HF"))

#Create survival object
time <- subset_data_OS_clean$`OS, months`
status<-subset_data_OS_clean$'Died1 (cut off 11/28/25)'
data.OS<- data.frame(time= time, status = status, Arm)

# Fit Kaplan-Meier model
km_fit_OS <- survfit(Surv(time, status) ~ Arm, data = data.OS)
summary(km_fit_OS)$table[, c("median", "0.95LCL", "0.95UCL")]


# Plot the survival curve default
ggsurvplot(km_fit_OS, data = data.OS, 
           risk.table = TRUE, # Show number at risk
           pval = TRUE,       # Show p-value
           conf.int = TRUE,   # Confidence interval
           title = "Overall Survival Curve",
           xlab = "Time (Months)",
           ylab = "Overall Survival Probability")  


# Plot the survival curve
ggsurvplot(km_fit_OS, data = data.OS, 
           risk.table = TRUE, # Show number at risk
           pval = TRUE,       # Show p-value
           conf.int = TRUE,   # Confidence interval
           title = "Overall Survival Curve",
           xlab = "Time (Months)",
           ylab = "Overall Survival Probability",
           palette = c("#90EE90", "#008000"))  

#Get estimates for median follow up time
rev_km_fit_OS <- survfit(Surv(time, 1 - status) ~ 1, data.OS)  # Reverse KM
rev_km_fit_OS

# Fit Cox Proportional Hazards Model with Firth Correction
cox_firth_OS <- coxphf(Surv(time, status) ~ Arm, data = data.OS)

#Get estimates of hazard ratios
summary(cox_firth_OS)

#Landmark analysis for event free survival

# Define the landmark time (in months)
landmark_time <- 12

#Created a binary outcome EFS.cat (EFS at 12 months as a Yes/No based on whether subject experienced event at time ≤ 12 months)
data.OS<- data.OS %>%
  mutate(OS.cat = ifelse(time <= 12, "Yes", "No"))

#Assess whether the proportion of subjects who are event-free at 12 months is different between the treatment arms
fisher.test(table(data.OS$Arm, data.OS$OS.cat), simulate.p.value = TRUE)

