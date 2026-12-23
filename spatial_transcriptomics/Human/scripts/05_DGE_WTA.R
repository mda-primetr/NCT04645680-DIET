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
  "target_Data_WTA_tumorQC.RDS"
))

# Random seed for reproducibility
set.seed(42)

# ┌────────────────────────────────────────────────────────────────────────────────┐
# │ Subset: Post                                                                   │
# └────────────────────────────────────────────────────────────────────────────────┘
subset_data <- target_Data_WTA[, pData(target_Data_WTA)$Timepoint == "Post"]

# ┌────────────────────────────────────────────────────────────────────────────────┐
# │ Gene pre-filtering                                                             │
# └────────────────────────────────────────────────────────────────────────────────┘

# Mean expression filter
mean_values <- assayDataApply(subset_data,
  elt = "log_q_bgsub",
  MARGIN = 1, mean, na.rm = TRUE
)
valid_genes_mean <- names(mean_values)[mean_values >= 1]
subset_data <- subset(subset_data, TargetName %in% valid_genes_mean)

# Remove flat genes
sd_values <- assayDataApply(subset_data,
  elt = "log_q_bgsub",
  MARGIN = 1, sd, na.rm = TRUE
)
sd_threshold <- quantile(sd_values, 0.10, na.rm = TRUE)
valid_genes_sd <- names(sd_values)[sd_values >= sd_threshold]
subset_data <- subset(subset_data, TargetName %in% valid_genes_sd)

# ┌────────────────────────────────────────────────────────────────────────────────┐
# │ Linear mixed model: ~ Arm + (1 | Patient)                                      │
# └────────────────────────────────────────────────────────────────────────────────┘

# Modified from GeoMxTools:mixedModelDE() by Bruker
# Adds per gene diagnostics to identify singular fits and convergence issues
# (due to small sample size)
mixedOutmc <- mixedModelDE_diag(subset_data,
  elt = "log_q_bgsub",
  modelFormula = ~ Arm + (1 | Patient),
  groupVar = "Arm",
  pAdjust = NULL,
  singularTol = 5e-3
)

# ┌────────────────────────────────────────────────────────────────────────────────┐
# │ Format results                                                                 │
# └────────────────────────────────────────────────────────────────────────────────┘

r_test <- do.call(rbind, mixedOutmc["lsmeans", ])
tests <- rownames(r_test)
r_test <- as.data.frame(r_test)
r_test$Contrast <- tests
r_test$Gene <- unlist(lapply(
  colnames(mixedOutmc),
  rep, nrow(mixedOutmc["lsmeans", ][[1]])
))

diag_df <- do.call(rbind, lapply(mixedOutmc["diag", ], as.data.frame))
diag_df$Gene <- colnames(mixedOutmc)
diag_df$singular <- as.logical(diag_df$singular)
diag_df$converged <- as.logical(diag_df$converged)
r_test <- merge(r_test, diag_df[, c("Gene", "singular", "converged", "df")],
  by = "Gene", all.x = TRUE
)
r_test$excluded <- r_test$singular | !r_test$converged
r_test$Subset <- "R_Post"

DGE_R_Post_by_Arm_singular <- r_test[r_test$excluded, , drop = FALSE]
DGE_R_Post_by_Arm_singular <- DGE_R_Post_by_Arm_singular[, c(
  "Gene", "Subset", "Contrast", "Estimate",
  "Pr(>|t|)", "df", "singular", "converged"
)]

r_test <- r_test[!r_test$excluded, , drop = FALSE]

# BH correction (non-excluded genes only)
r_test$FDR <- p.adjust(r_test$`Pr(>|t|)`, method = "BH")

r_test <- r_test[, c(
  "Gene", "Subset", "Contrast", "Estimate",
  "Pr(>|t|)", "df", "FDR"
)]

DGE_R_Post_by_Arm <- as.data.frame(r_test)

# ┌────────────────────────────────────────────────────────────────────────────────┐
# │ Save object                                                                    │
# └────────────────────────────────────────────────────────────────────────────────┘

saveRDS(DGE_R_Post_by_Arm, here::here(
  "output", "processed_data", "DGE_R_Post_by_Arm.RDS"
))

# ┌────────────────────────────────────────────────────────────────────────────────┐
# │ Save csv                                                                       │
# └────────────────────────────────────────────────────────────────────────────────┘

write.csv(DGE_R_Post_by_Arm, here::here(
  "output", "tables", "DGE_R_Post_by_Arm.csv"
), row.names = FALSE)
