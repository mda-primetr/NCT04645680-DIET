# ┌────────────────────────────────────────────────────────────────────────────────┐
# │Code based on GeoMXTools vignette by Jason Reeves, Prajan Divakar, Nicole       |
# |Ortogero, Maddy Griswold, Zhi Yang, Stephanie Zimmerman, Rona Vitancol, and     |
# | David Henderson (nanoString/Bruker Spatial)                                    |
# └────────────────────────────────────────────────────────────────────────────────┘

# ┌────────────────────────────────────────────────────────────────────────────────┐
# │ Load files                                                                     │
# └────────────────────────────────────────────────────────────────────────────────┘

library(here)
source(here::here("src", "Libraries.R")) # Libraries
source(here::here("src", "Functions.R")) # Shared functions across R. scripts

# Create folders
dir.create(here::here("output", "figures"), recursive = TRUE, showWarnings = FALSE)
dir.create(here::here("output", "tables"), recursive = TRUE, showWarnings = FALSE)
dir.create(here::here("output", "processed_data"), recursive = TRUE, showWarnings = FALSE)

# nanoString object
Data <- readRDS(here::here("input_files", "Mouse_data.RDS"))

# Probe set information
modules <- readRDS(here::here("input_files", "Modules.RDS"))

# Random seed for reproducibility
set.seed(42)

# ┌────────────────────────────────────────────────────────────────────────────────┐
# │ Pre-processing                                                                 │
# └────────────────────────────────────────────────────────────────────────────────┘

# Shift 0 counts to one
Data <- shiftCountsOne(Data, useDALogic = TRUE)

# ┌────────────────────────────────────────────────────────────────────────────────┐
# │ ROI QC                                                                         │
# └────────────────────────────────────────────────────────────────────────────────┘

# QC parameters
QC_params <-
  list(
    minSegmentReads = 1000,
    percentTrimmed = 80,
    percentStitched = 80,
    percentAligned = 80,
    percentSaturation = 50,
    minNegativeCount = 1,
    maxNTCCount = 9000,
    minNuclei = 50,
    minArea = 1000
  )

# Set ROI QC flags
Data <- setSegmentQCFlags(Data, qcCutoffs = QC_params)

# Collate QC Results
QCResults <- protocolData(Data)[["QCFlags"]]
flag_columns <- colnames(QCResults)
QC_Summary <- data.frame(
  Pass = colSums(!QCResults[, flag_columns]),
  Warning = colSums(QCResults[, flag_columns])
)

QCResults$QCStatus <- apply(QCResults, 1L, function(x) {
  ifelse(sum(x) == 0L, "PASS", "WARNING")
})

QC_Summary["TOTAL FLAGS", ] <- c(
  sum(QCResults[, "QCStatus"] == "PASS"),
  sum(QCResults[, "QCStatus"] == "WARNING")
)

# Print QC summary
QC_Summary %>%
  kbl() %>%
  kable_minimal(full_width = F)

# Show all NTC values
table(NTC_Count = sData(Data)$NTC)

# Remove ROIs that failed QC
Data <- Data[, QCResults$QCStatus == "PASS"]

# ┌────────────────────────────────────────────────────────────────────────────────┐
# │ Probe QC                                                                       │
# └────────────────────────────────────────────────────────────────────────────────┘

# Set probe QC flags
Data <- setBioProbeQCFlags(Data,
  qcCutoffs = list(
    minProbeRatio = 0.1,
    percentFailGrubbs = 20
  ),
  removeLocalOutliers = TRUE
)

ProbeQCResults <- fData(Data)[["QCFlags"]]

# Exclude outlier probes
ProbeQCPassed <- subset(
  Data,
  fData(Data)[["QCFlags"]][, c("LowProbeRatio")] == FALSE &
    fData(Data)[["QCFlags"]][, c("GlobalGrubbsOutlier")] == FALSE
)

Data <- ProbeQCPassed

# ┌────────────────────────────────────────────────────────────────────────────────┐
# │ Collapse probes                                                                │
# └────────────────────────────────────────────────────────────────────────────────┘

# Create gene-level count data
target_Data <- aggregateCounts(Data)

# ┌────────────────────────────────────────────────────────────────────────────────┐
# │ Limit of quantification (LOQ)                                                  │
# └────────────────────────────────────────────────────────────────────────────────┘

# Define LOQ SD threshold and minimum value
cutoff <- 2
minLOQ <- 2

# Calculate LOQ per module
LOQ <- data.frame(row.names = colnames(target_Data))

for (module in modules) {
  vars <- paste0(c("NegGeoMean_", "NegGeoSD_"), module)
  if (all(vars[1:2] %in% colnames(pData(target_Data)))) {
    LOQ[, module] <- pmax(
      minLOQ,
      pData(target_Data)[, vars[1]] *
        pData(target_Data)[, vars[2]]^cutoff
    )
  }
}

# Add LOQ to pData
pData(target_Data)$LOQ <- LOQ

# Determine genes > LOQ
LOQ_Mat <- c()
for (module in modules) {
  ind <- fData(target_Data)$Module == module
  Mat_i <- t(esApply(target_Data[ind, ],
    MARGIN = 1,
    FUN = function(x) {
      x > LOQ[, module]
    }
  ))
  LOQ_Mat <- rbind(LOQ_Mat, Mat_i)
}

LOQ_Mat <- LOQ_Mat[fData(target_Data)$TargetName, ]

# ┌────────────────────────────────────────────────────────────────────────────────┐
# │  Gene detection rates                                                          │
# └────────────────────────────────────────────────────────────────────────────────┘

# Calculate gene detection per ROI
pData(target_Data) <- pData(target_Data) %>%
  mutate(
    GenesDetected = colSums(LOQ_Mat, na.rm = TRUE),
    GeneDetectionRate = GenesDetected / nrow(target_Data)
  )

# Determine detection thresholds: 1%, 5%, 10%, 15%, >15%
pData(target_Data)$DetectionThreshold <-
  cut(pData(target_Data)$GeneDetectionRate,
    breaks = c(0, 0.01, 0.05, 0.1, 0.15, 1),
    labels = c("<1%", "1-5%", "5-10%", "10-15%", ">15%")
  )

# Create color palette
colors_6 <- c(
  "#E41A1C", "#377EB8", "#4DAF4A", "#984EA3", "#ff8000d3",
  "gold1", "deeppink2"
)

# Create factors for plotting
pData(target_Data)$Compartment <- factor(pData(target_Data)$Compartment, levels = c(
  "Tumor"
))

# Plot gene detection per ROI
ggplot(
  pData(target_Data),
  aes(x = DetectionThreshold)
) +
  geom_bar(aes(fill = Compartment), alpha = 0.8, width = 0.5) +
  geom_text(
    stat = "count", aes(label = after_stat(count)), vjust = -0.5,
    size = 3
  ) +
  scale_fill_manual(values = colors_6) +
  theme_bw(base_size = 12) +
  theme(
    legend.key.size = unit(0.4, "cm"), panel.grid.major = element_blank(),
    panel.grid.minor = element_blank()
  ) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1))) +
  labs(
    x = "Gene detection rate",
    y = "ROI, #",
    fill = "Compartment"
  )

# Remove ROIs with < 10% gene detection rate
target_Data <- target_Data[, pData(target_Data)$GeneDetectionRate >= 0.10]

# Calculate gene detection rate across study
# - DetectedSegments: The total count of ROIs where each gene is detected.
# - DetectionRate: The proportion of samples in which each gene is detected.

LOQ_Mat <- LOQ_Mat[, colnames(target_Data)]
fData(target_Data) <- fData(target_Data) %>%
  mutate(
    DetectedSegments = rowSums(LOQ_Mat, na.rm = TRUE),
    DetectionRate = DetectedSegments / nrow(pData(target_Data))
  )

# Create cut-offs
plot_detect <- data.frame(Freq = c(1, 5, 10, 20, 30, 50))
plot_detect$Number <-
  unlist(lapply(
    c(0.01, 0.05, 0.1, 0.2, 0.3, 0.5),
    function(x) {
      sum(fData(target_Data)$DetectionRate >= x)
    }
  ))

# Calculate the proportion of genes meeting each threshold relative to the total number of genes
plot_detect$Rate <- plot_detect$Number / nrow(fData(target_Data))

# Set the row names of the data frame to the frequency thresholds for clearer reference
rownames(plot_detect) <- plot_detect$Freq

# Plot the proportion of genes detected above the LOQ across different ROI thresholds
ggplot(plot_detect, aes(x = as.factor(Freq), y = Rate, fill = Rate)) +
  geom_bar(stat = "identity") +
  geom_text(aes(label = formatC(Number, format = "d", big.mark = ",")),
    vjust = 1.6, color = "black", size = 3
  ) +
  scale_fill_gradient2(
    low = "orange2", mid = "lightblue",
    high = "dodgerblue3", midpoint = 0.65,
    limits = c(0, 1),
    labels = scales::percent
  ) +
  theme_bw(base_size = 9) +
  theme(
    legend.key.size = unit(0.3, "cm"), panel.grid.major = element_blank(),
    panel.grid.minor = element_blank()
  ) +
  scale_y_continuous(
    labels = scales::percent, limits = c(0, 1),
    expand = expansion(mult = c(0, 0))
  ) +
  labs(
    x = "% of ROIs",
    y = str_wrap("Genes Detected, % of Panel > LOQ", width = 16)
  )

# Get negative probes
negativeProbefData <- subset(fData(target_Data), CodeClass == "Negative")
neg_probes <- unique(negativeProbefData$TargetName)

# Subset to genes detected in 5% of ROIs. Manually add negative probes
target_Data <- target_Data[fData(target_Data)$DetectionRate >= 0.05 |
  fData(target_Data)$TargetName %in% neg_probes, ]

# ┌────────────────────────────────────────────────────────────────────────────────┐
# │ Subset nanoString object                                                       │
# └────────────────────────────────────────────────────────────────────────────────┘

# Subset WTA counts prior to 02_Normalization.R
target_Data_WTA <- subset(target_Data, Module == "Mm_R_NGS_WTA_v2.0")

saveRDS(target_Data_WTA, here::here(
  "output", "processed_data",
  "target_Data_WTA_post_QC.RDS"
))
