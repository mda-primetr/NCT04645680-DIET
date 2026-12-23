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
DGE_Tumor_by_Diet <- readRDS(here::here(
    "output", "processed_data",
    "DGE_Tumor_by_Diet.RDS"
))

# ┌────────────────────────────────────────────────────────────────────────────────┐
# │ GSEA using GO Biological Process                                               │
# └────────────────────────────────────────────────────────────────────────────────┘

# Use all genes
genes <- DGE_Tumor_by_Diet %>%
    dplyr::select(Gene, Estimate, `Pr(>|t|)`)

# Convert symbols to Entrez and remove duplicates
genes_Entrez <- bitr(genes$Gene, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Mm.eg.db) %>%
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
df_fgsea_GO_BP_Tumor_by_Diet <- as.data.frame(fgsea_GO_BP)

# Remove leadingEdge
df_fgsea_GO_BP_Tumor_by_Diet <- df_fgsea_GO_BP_Tumor_by_Diet %>%
    dplyr::select(-leadingEdge)

# ┌────────────────────────────────────────────────────────────────────────────────┐
# │ Save object                                                                    │
# └────────────────────────────────────────────────────────────────────────────────┘

saveRDS(df_fgsea_GO_BP_Tumor_by_Diet, file = here("output", "processed_data",
 "GSEA_GO_BP_Tumor_by_Diet.RDS"))

 # ┌────────────────────────────────────────────────────────────────────────────────┐
 # │ Save csv                                                                       │
 # └────────────────────────────────────────────────────────────────────────────────┘

 write.csv(
    df_fgsea_GO_BP_Tumor_by_Diet,
    file = here("output", "tables", "GSEA_GO_BP_Tumor_by_Diet.csv"),
    row.names = FALSE
)

# ┌────────────────────────────────────────────────────────────────────────────────┐
# │ GO BP bubble plot: High fiber (highlight)                                      │
# └────────────────────────────────────────────────────────────────────────────────┘

# Selected immune gene sets
immune_genesets <- c(
  GOBP_ADAPTIVE_IMMUNE_RESPONSE       = "Adaptive immune response",
  GOBP_LYMPHOCYTE_MEDIATED_IMMUNITY   = "Lymphocyte mediated immunity",
  GOBP_B_CELL_MEDIATED_IMMUNITY       = "B cell mediated immunity",
  GOBP_INNATE_IMMUNE_RESPONSE         = "Innate immune response",
  GOBP_ALPHA_BETA_T_CELL_ACTIVATION   = "Alpha-beta T cell activation",
  GOBP_RESPONSE_TO_TYPE_II_INTERFERON = "Response to type II interferon"
)

df_high_fiber <- df_fgsea_GO_BP_Tumor_by_Diet %>%
filter(pathway %in% names(immune_genesets)) %>%
mutate(
  NES_group = "High fiber",
  FDR_size = -log10(padj),
  label = factor(immune_genesets[as.character(pathway)],
                   levels = rev(immune_genesets))
)

# Bubble plot
ggplot(df_high_fiber,
       aes(x = NES_group, y = label, size = FDR_size, color = NES)) +
  geom_point() +
  scale_size_continuous(range = c(1, 3.5), breaks = c(10, 20)) +
  scale_color_gradient(
    low = "#d9ead3", high = "#0b3d17",
    breaks = c(2.3, 2.4)
  ) +
  labs(x = NULL, y = NULL,
       size = expression("-log"[10] * "(FDR)"),
       color = "NES") +
  theme_publication +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.ticks.length = unit(2, "pt"),
    legend.box = "vertical",
    legend.title = element_text(size = 7),
    panel.widths = unit(17, "pt")
  ) +
  guides(
    color = guide_colorbar(order = 1, barheight = unit(22, "pt"),
                           barwidth = unit(5, "pt")),
    size = guide_legend(order = 2)
  )

ggsave(
  filename = here("output", "figures", "GSEA_GO_BP_Tumor_High_fiber_highlight_bubble_plot.pdf"),
  width = 60, height = 32, units = "mm",
  device = cairo_pdf
)

# ┌────────────────────────────────────────────────────────────────────────────────┐
# │ GO BP Bubble Plot: Low fiber                                                   │
# └────────────────────────────────────────────────────────────────────────────────┘

# Top 10 pathways by NES
df_low_fiber <- df_fgsea_GO_BP_Tumor_by_Diet %>%
  filter(padj < 0.05, pval < 0.05, NES < 0) %>%
  slice_min(NES, n = 10, with_ties = FALSE) %>%
  mutate(
    NES_group = "Low fiber",
    FDR_size = -log10(padj),
    label = str_remove(pathway, "^GOBP_"),
    label = str_replace_all(label, "_", " "),
    label = str_to_sentence(str_to_lower(label)),
    label = str_wrap(label, width = 22),
    label = reorder(label, abs(NES))
  )

# Bubble plot
ggplot(df_low_fiber,
       aes(x = NES_group, y = label, size = FDR_size, color = NES)) +
  geom_point() +
  scale_size_continuous(
    range = c(1, 3.5),
    breaks = c(ceiling(min(df_low_fiber$FDR_size)),
               floor(max(df_low_fiber$FDR_size)))
  ) +
  scale_color_gradient(
    low = "#909294", high = "#ededee",
    breaks = c(ceiling(min(df_low_fiber$NES) * 20) / 20,
               floor(max(df_low_fiber$NES) * 20) / 20)
  ) +
  labs(x = NULL, y = NULL,
       size = "−log₁₀\n(FDR)",
       color = "NES") +
  theme_publication +
  theme(
    axis.text.x = element_blank(),
    axis.text.y = element_text(lineheight = 0.85),
    legend.text = element_text(margin = margin(l = 2)),
    axis.ticks.x = element_blank(),
    axis.ticks.length = unit(2, "pt"),
    legend.title = element_text(size = 7, lineheight = 1.15),
    legend.position = "right",
    legend.box = "vertical",
    legend.box.just = "left",
    panel.widths = unit(20, "pt")
  ) +
  guides(
    color = guide_colorbar(order = 1, barheight = unit(22, "pt"),
                           barwidth = unit(5, "pt")),
    size = guide_legend(order = 2)
  )

ggsave(
  filename = here("output", "figures", "GSEA_GO_BP_Tumor_Low_fiber_bubble_plot_pub.pdf"),
  width = 45, height = 70, units = "mm",
  device = cairo_pdf
)
