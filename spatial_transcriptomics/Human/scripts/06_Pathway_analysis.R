# ┌────────────────────────────────────────────────────────────────────────────────┐
# │ Load files                                                                     │
# └────────────────────────────────────────────────────────────────────────────────┘

library(here)
source(here::here("src", "Libraries.R")) # Libraries
source(here::here("src", "Functions.R")) # Shared functions across R. scripts
source(here::here("src", "Gene_sets.R")) # Gene sets used

# Random seed for reproducibility
set.seed(42)

# DGE object
DGE_R_Post_by_Arm <- readRDS(here::here(
    "output", "processed_data",
    "DGE_R_Post_by_Arm.RDS"
))

# ┌────────────────────────────────────────────────────────────────────────────────┐
# │GSEA using GO Biological Process                                                │
# └────────────────────────────────────────────────────────────────────────────────┘

# Since small sample size, we will use all genes tested in DGE for GSEA ranking,
# regardless of significance to focus on large-scale biological processes rather
# than individual genes.
genes <- DGE_R_Post_by_Arm %>%
    dplyr::select(Gene, Estimate, `Pr(>|t|)`)

# Convert symbols to Entrez and remove duplicates
genes_Entrez <- bitr(genes$Gene, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db) %>%
    distinct(ENTREZID, .keep_all = TRUE)

# Create named vector of Entrez IDs and signed -log10(p-value) scores, sorted by descending rank
genes_en <- as.data.frame(genes[genes$Gene %in% genes_Entrez$SYMBOL, ]) %>%
    mutate(
        Entrez = genes_Entrez$ENTREZID,
        signed_p = -log10(pmin(`Pr(>|t|)`, 1)) * sign(Estimate)
    ) %>%
    na.omit() %>%
    dplyr::select(Entrez, signed_p) %>%
    arrange(desc(signed_p)) %>%
    tibble::deframe()

# Restrict to minSize = 50 to avoid noise from small gene sets
fgsea_GO_BP <- fgsea(GO_BP_fgsea, genes_en, minSize = 50, eps = 0)

# Convert to data frame
df_fgsea_GO_BP_R_Post_by_Arm <- as.data.frame(fgsea_GO_BP)

# Remove leadingEdge
df_fgsea_GO_BP_R_Post_by_Arm <- df_fgsea_GO_BP_R_Post_by_Arm %>%
    dplyr::select(-leadingEdge)

# ┌────────────────────────────────────────────────────────────────────────────────┐
# │ Save object                                                                    │
# └────────────────────────────────────────────────────────────────────────────────┘

saveRDS(df_fgsea_GO_BP_R_Post_by_Arm, file = here("output", "processed_data",
"GSEA_GO_BP_R_Post_by_Arm.RDS"))

# ┌────────────────────────────────────────────────────────────────────────────────┐
# │ Save csv                                                                       │
# └────────────────────────────────────────────────────────────────────────────────┘

write.csv(
    df_fgsea_GO_BP_R_Post_by_Arm,
    file = here("output", "tables", "GSEA_GO_BP_R_Post_by_Arm.csv"),
    row.names = FALSE
)

# ┌────────────────────────────────────────────────────────────────────────────┐
# │ GO BP Bubble Plot                                                          │
# └────────────────────────────────────────────────────────────────────────────┘

# Selected immune gene sets (nominal p < 0.05)
immune_genesets <- c(
    GOBP_POSITIVE_REGULATION_OF_PRODUCTION_OF_MOLECULAR_MEDIATOR_OF_IMMUNE_RESPONSE =
        "Positive regulation of production of molecular mediator of immune response",
    GOBP_CYTOSOLIC_PATTERN_RECOGNITION_RECEPTOR_SIGNALING_PATHWAY =
        "Cytosolic pattern recognition receptor signaling pathway",
    GOBP_B_CELL_ACTIVATION                    = "B cell activation",
    GOBP_IMMUNE_SYSTEM_DEVELOPMENT            = "Immune system development",
    GOBP_ACTIVATION_OF_INNATE_IMMUNE_RESPONSE = "Activation of innate immune response",
    GOBP_LYMPHOCYTE_ACTIVATION                = "Lymphocyte activation"
)

df_R_Post_immune <- df_fgsea_GO_BP_R_Post_by_Arm %>%
    filter(pathway %in% names(immune_genesets)) %>%
    mutate(
        NES_group = "High fiber", # only showing one contrast
        pval_size = -log10(pval),
        label = factor(immune_genesets[as.character(pathway)],
        levels = rev(immune_genesets))
    )

# Bubble plot of selected immune gene sets
ggplot(df_R_Post_immune,
    aes(x = NES_group, y = label, size = pval_size, color = NES)) +
    geom_point() +
    scale_size_continuous(range = c(1, 3.5), breaks = c(1.4, 1.6, 1.8)) +
    scale_color_gradient(low = "#d9ead3", high = "#0b3d17")+
    scale_y_discrete(labels = ~ str_wrap(.x, width = 30)) +
    labs(x = NULL, y = NULL,
    size = expression("-log"[10] * "(p-value)"),
    color = "NES") +
    theme_publication +
    theme(
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      panel.widths = unit (17, "pt")
    )+
    guides(
        color = guide_colorbar(order = 1, barheight = unit(22, "pt"),
        barwidth = unit(5, "pt")),
        size = guide_legend(order = 2)
    )

ggsave(
    filename = here("output", "figures", "GSEA_GO_BP_R_Post_by_Arm_High_fiber_immune_bubble_plot.pdf"),
    width = 60, height = 53.4, units = "mm",
    device = cairo_pdf
)
