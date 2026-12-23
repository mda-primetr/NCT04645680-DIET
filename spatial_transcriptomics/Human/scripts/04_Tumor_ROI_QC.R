# ┌────────────────────────────────────────────────────────────────────────────────┐
# │ Tumor ROI QC                                                                   │
# └────────────────────────────────────────────────────────────────────────────────┘

library(here)
source(here::here("src", "Libraries.R")) # Libraries
source(here::here("src", "Functions.R")) # Shared functions across R. scripts

# WTA object
target_Data_WTA <- readRDS(here::here(
    "output", "processed_data", "target_Data_WTA_with_factors.RDS"
))

# Random seed for reproducibility
set.seed(42)

# ┌────────────────────────────────────────────────────────────────────────────────┐
# │ Melanoma score                                                                 │
# └────────────────────────────────────────────────────────────────────────────────┘
melanoma_score <- c(
    "SOX10", "S100B", "S100A1", "MIA", "CSPG4", "TFAP2A", "ERBB3", "PLP1", "MPZ",
    "CDH19", "BCAN", "MLANA", "PMEL", "TYR", "DCT", "MITF", "MLPH", "GPR143",
    "SLC45A2", "EDNRB"
)
# Calculate melanoma score for each ROI
expr  <- assayDataElement(target_Data_WTA, elt = "log_q_bgsub")
genes <- intersect(melanoma_score, rownames(expr))
melanoma_score <- colMeans(expr[genes,, drop = FALSE])

# ┌────────────────────────────────────────────────────────────────────────────────┐
# │ Melanoma QC                                                                    │
# └────────────────────────────────────────────────────────────────────────────────┘
metadata <- pData(target_Data_WTA)%>%
    mutate(
        Melanoma_score = melanoma_score,
        Tumor_QC_pass = ifelse(
          Location %in% "Tumor",
          Melanoma_score > max(Melanoma_score[Location %in% "Tumor_bed"]), NA
        )
    )

pData(target_Data_WTA) <- metadata

# Summary
metadata %>%
filter(Location == "Tumor") %>%
    group_by(Tumor_QC_pass) %>%
    summarise(n = n())

# ┌────────────────────────────────────────────────────────────────────────────────┐
# │ Drop failing Tumor ROIs                                                        │
# └────────────────────────────────────────────────────────────────────────────────┘
target_Data_WTA <- target_Data_WTA[, !pData(target_Data_WTA)$Tumor_QC_pass %in% FALSE]

# ┌────────────────────────────────────────────────────────────────────────────────┐
# │ Save object                                                                    │
# └────────────────────────────────────────────────────────────────────────────────┘

saveRDS(target_Data_WTA, here::here(
    "output", "processed_data", "target_Data_WTA_tumorQC.RDS"
))
