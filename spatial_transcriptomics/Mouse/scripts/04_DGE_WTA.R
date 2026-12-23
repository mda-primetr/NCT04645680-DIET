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
  "target_Data_WTA_with_factors.RDS"
))

# Random seed for reproducibility
set.seed(42)

# ┌────────────────────────────────────────────────────────────────────────────────┐
# │ Subset: Tumor                                                                  │
# └────────────────────────────────────────────────────────────────────────────────┘

subset_data <- target_Data_WTA[, pData(target_Data_WTA)$Compartment == "Tumor"]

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
# │ Linear mixed model: ~ Diet + (1 | Mouse)                                       │
# └────────────────────────────────────────────────────────────────────────────────┘

# Modified from GeoMxTools:mixedModelDE() by Bruker
# Adds per gene diagnostics to identify singular fits and convergence issues
mixedOutmc <- mixedModelDE_diag(subset_data,
  elt = "log_q_bgsub",
  modelFormula = ~ Diet + (1 | Mouse),
  groupVar = "Diet",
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
r_test$Subset <- "Tumor"

DGE_Tumor_by_Diet_singular <- r_test[r_test$excluded, , drop = FALSE]
DGE_Tumor_by_Diet_singular <- DGE_Tumor_by_Diet_singular[, c(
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

DGE_Tumor_by_Diet <- as.data.frame(r_test)

# ┌────────────────────────────────────────────────────────────────────────────────┐
# │ Save object                                                                   │
# └────────────────────────────────────────────────────────────────────────────────┘

saveRDS(DGE_Tumor_by_Diet, here::here(
  "output", "processed_data", "DGE_Tumor_by_Diet.RDS"
))

# ┌────────────────────────────────────────────────────────────────────────────────┐
# │ Save csv                                                                       │
# └────────────────────────────────────────────────────────────────────────────────┘

write.csv(DGE_Tumor_by_Diet, here::here(
  "output", "tables", "DGE_Tumor_by_Diet.csv"
), row.names = FALSE)

# ┌────────────────────────────────────────────────────────────────────────────────┐
# │ Volcano                                                                        │
# └────────────────────────────────────────────────────────────────────────────────┘

# Selected genes to highlight
Genes <- c(
  # Cytotoxic-associated
  "Klrc1", "Klrk1", "Cd247", "Fas", "Cd8a", "Ifng",
  # Top low fiber
  "Tnc", "Smoc2", "Folr2", "Sox4", "Cd276"
)

# Plot volcano plot
set.seed(42)
add_volcano(DGE_Tumor_by_Diet, theme_size = 8) +
  scale_shape_manual(values = c(21, 21, 21)) +
  labs(x = expression("Low fiber  <-- log"[2] * "FC -->  Standard chow")) +
  scale_fill_manual(values = c(
    `Not Significant` = "grey60",
    `Up-regulated` = "#275b2e",
    `Down-regulated` = "#B7B9BA"
  )) +
  geom_label_repel(aes(x = Estimate, y = -log10(`Pr(>|t|)`), label = Gene),
    data = subset(DGE_Tumor_by_Diet, Gene %in% Genes), size = 2.5, label.padding = 0.1,
    max.overlaps = 25, color = "black", fontface = "italic", alpha = 0.8, inherit.aes = FALSE,
    seed = 42,
    box.padding = 0.15,
    segment.size = 0.15,
    segment.color = "gray60"
  )

# ┌────────────────────────────────────────────────────────────────────────────────┐
# │ Save volcano pdf                                                               │
# └────────────────────────────────────────────────────────────────────────────────┘
ggsave(
  file = here("output", "figures", "DGE_Tumor_by_Diet_volcano_plot.pdf"),
  width = 170 / 72, height = 125 / 72, units = "in"
)
