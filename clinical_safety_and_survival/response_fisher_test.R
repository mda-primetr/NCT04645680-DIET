library(readxl)
library(dplyr)

clin <- read_excel("Clinical_MetaData_revisedforNMsumission_submitted.xlsx",
                   sheet = "Full Clinical Data")

df <- clin %>%
  filter(Cohort != "Adjuvant",
         `EndOf InterventionRECISTResponse` != "NE") %>%
  mutate(
    Arm    = factor(Arm, levels = c("F", "C"), labels = c("High fiber", "Control")),
    Cohort = factor(Cohort),
    CR     = factor(ifelse(`EndOf InterventionRECISTResponse` == "CR", "CR", "Non-CR"),
                    levels = c("CR", "Non-CR"))
  )
# Arm vs CR, all non-adjuvant patients pooled ----
tab_all <- table(df$Arm, df$CR)
tab_all
fisher.test(tab_all)

# Arm vs CR within each cohort ----
  lapply(split(df, df$Cohort), function(d) {
    tab <- table(d$Arm, d$CR)
    list(table = tab, test = fisher.test(tab))
  })

# Arm vs CR stratified by cohort  ----
# (exact Cochran-Mantel-Haenszel testthe stratified extension of Fisher's exact test)
tab_strat <- table(df$Arm, df$CR, df$Cohort)
mantelhaen.test(tab_strat, exact = TRUE)




library(dplyr)

cr_counts <- function(d, arm) {
  sprintf("%d/%d", sum(d$Arm == arm & d$CR == "CR"), sum(d$Arm == arm))
}

run_fisher <- function(d, label) {
  data.frame(
    Comparison    = label,
    High_fiber_CR = cr_counts(d, "High fiber"),
    Control_CR    = cr_counts(d, "Control"),
    p_value       = round(fisher.test(table(d$Arm, d$CR))$p.value, 3)
  )
}

results <- bind_rows(
  run_fisher(df, "Pooled"),
  lapply(levels(droplevels(df$Cohort)), function(co) {
    run_fisher(filter(df, Cohort == co), co)
  })
)

print(results, row.names = FALSE)
# 

# Patient-level summary (non-adjuvant) ----
patient_tab <- df %>%
  select(On_Study_ID,
         Cohort,
         Arm,
         Response = `EndOf InterventionRECISTResponse`,
         CR) %>%
  arrange(Cohort, Arm, CR, Response)

print(patient_tab, n = Inf)

# Optional: save
# write.csv(patient_tab, "patient_CR_summary.csv", row.names = FALSE)