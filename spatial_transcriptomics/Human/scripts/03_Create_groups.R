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
# │ Create factors                                          │
# └────────────────────────────────────────────────────────────────────────────────┘

pData(target_Data_WTA) <- pData(target_Data_WTA) %>%
  mutate(
    # Patient: De-identified ID
    Patient = factor(paste0("P", Patient)),

    # Location: Pathology-selected regions
    Location = factor(Location, levels = c("Tumor", "Tumor_bed")),

    # Group: Type of ROI (Tumor, Tumor_bed, LA_GC = lymphoid aggregate
    # or lymphoid aggregate with germinal center)
    Group = factor(Group, levels = c(
      "Tumor", "Tumor_bed", "LA_GC"
    )),

    # Response: "R" (responder; pCR)
    Response = factor(Response, levels = c("R")),

    # Arm: Diet arm (Fiber / Control)
    Arm = factor(Arm, levels = c("Fiber", "Control")),

    # Timepoint: "Pre" vs "Post" intervention
    Timepoint = factor(Timepoint, levels = c("Pre", "Post"))
  )

# ┌────────────────────────────────────────────────────────────────────────────────┐
# │ Save object                                                                    │
# └────────────────────────────────────────────────────────────────────────────────┘

saveRDS(target_Data_WTA, here::here(
  "output", "processed_data",
  "target_Data_WTA_with_factors.RDS"
))
