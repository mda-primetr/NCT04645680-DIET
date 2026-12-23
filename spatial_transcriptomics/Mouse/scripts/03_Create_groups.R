# ┌────────────────────────────────────────────────────────────────────────────────┐
# │Code based on GeoMXTools vignette by Jason Reeves, Prajan Divakar, Nicole       |
# |Ortogero, Maddy Griswold, Zhi Yang, Stephanie Zimmerman, Rona Vitancol, and     |
# | David Henderson (nanoString)                                                   |
# └────────────────────────────────────────────────────────────────────────────────┘

# ┌────────────────────────────────────────────────────────────────────────────────┐
# │ Load files                                                                     │
# └────────────────────────────────────────────────────────────────────────────────┘
library(here)
source(here::here("src", "Libraries.R")) # Libraries
source(here::here("src", "Functions.R")) # Shared functions across R. scripts

# WTA object
target_Data_WTA <- readRDS(here::here(
  "output", "processed_data",
  "target_Data_WTA_norm.RDS"
))

# Random seed for reproducibility
set.seed(42)

# ┌────────────────────────────────────────────────────────────────────────────────┐
# │ Transform data                                                                 │
# └────────────────────────────────────────────────────────────────────────────────┘

# Log samples
assayDataElement(object = target_Data_WTA, elt = "log_q_bgsub") <-
  assayDataApply(target_Data_WTA, 2, FUN = log, base = 2, elt = "q_norm_bgsub_1")

# Remove Negprobe
target_Data_WTA <- subset(target_Data_WTA, TargetName != "NegProbe-WTX")

# ┌────────────────────────────────────────────────────────────────────────────────┐
# │ Create factors                                                                 │
# └────────────────────────────────────────────────────────────────────────────────┘

pData(target_Data_WTA) <- pData(target_Data_WTA) %>%
  mutate(
    # Mouse ID
    Mouse = factor(Mouse),

    # Compartment: Pathology-guided annotation
    Compartment = factor(Compartment, levels = c(
      "Tumor"
    )),

    # Diet: High fiber (standard chow) vs Low fiber (purified low-fiber diet)
    Diet = factor(Diet, levels = c("High_Fiber", "Low_Fiber"))
  )

# ┌────────────────────────────────────────────────────────────────────────────────┐
# │ Save object                                                                    │
# └────────────────────────────────────────────────────────────────────────────────┘

saveRDS(target_Data_WTA, here::here(
  "output", "processed_data",
  "target_Data_WTA_with_factors.RDS"
))
