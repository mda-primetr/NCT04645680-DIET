# ┌────────────────────────────────────────────────────────────────────────────────┐
# │ Load files                                                                     │
# └────────────────────────────────────────────────────────────────────────────────┘

library(here)
source(here::here("src", "Libraries.R")) # Libraries
source(here::here("src", "Functions.R")) # Shared functions across R. scripts
source(here::here("src", "Gene_sets.R")) # Gene sets used

# WTA object
target_Data_WTA <- readRDS(here::here(
    "output", "processed_data",
    "target_Data_WTA_with_factors.RDS"
))

# Random seed for reproducibility
set.seed(42)

# ┌────────────────────────────────────────────────────────────────────────────────┐
# │ mMCP counter                                                                   │
# └────────────────────────────────────────────────────────────────────────────────┘

# Extract normalized counts from the WTA object
df_data <- assayDataElement(target_Data_WTA, elt = "q_norm_bgsub")

# Run mMCP-counter using mouse gene symbols
mMCP <- mMCPcounter.estimate(df_data, features = "Gene.Symbol") %>%
    as.matrix()

# Add 1 to mMCP scores and log2 transform
mMCP <- log2(mMCP + 1)

# Merge metadata
df_mMCP <- as.data.frame(t(mMCP)) %>%
  mutate(
    Mouse = factor(pData(target_Data_WTA)$Mouse),
    Compartment = pData(target_Data_WTA)$Compartment,
    Diet = factor(pData(target_Data_WTA)$Diet,
                  levels = c("Low_Fiber", "High_Fiber"))
  )

# Immune cell types of interest
cells <- c("T cells", "NK cells", "Memory B cells")

# ┌────────────────────────────────────────────────────────────────────────────────┐
# │ High fiber (standard chow) vs Low fiber (purified low-fiber diet)              │
# └────────────────────────────────────────────────────────────────────────────────┘

# Mean mMCP score across tumor ROIs per mouse
MCP_mouse <- df_mMCP %>%
  filter(Compartment == "Tumor") %>%
  pivot_longer(cols = all_of(cells), names_to = "Cell", values_to = "mMCP_score") %>%
  mutate(Cell = factor(Cell, levels = cells)) %>%
  group_by(Cell, Mouse, Diet) %>%
  summarise(mMCP_score = mean(mMCP_score), .groups = "drop")

# Wilcoxon test per cell type
MCP_wilcox <- MCP_mouse %>%
  group_by(Cell) %>%
  summarise(
    pvalue = wilcox.test(mMCP_score ~ Diet,
                         exact = !anyDuplicated(mMCP_score))$p.value,
    .groups = "drop"
  ) %>%
  mutate(label = if_else(pvalue < 0.001, "p < 0.001",
                         sprintf("p = %.3f", pvalue)))

# ┌────────────────────────────────────────────────────────────────────────────────┐
# │ Boxplot of mean mMCP scores per mouse by diet                                  │
# └────────────────────────────────────────────────────────────────────────────────┘

ggplot(MCP_mouse, aes(
  x = Diet,
  y = mMCP_score, fill = Diet
)) +
  geom_boxplot(
    alpha = 0.8, width = 0.5, outlier.shape = NA,
    color = "black", linewidth = line_width
  ) +
  geom_dotplot(
    dotsize = 1.6, binaxis = "y", stackdir = "center",
    stroke = 0.5 * 96 / 72,
    show.legend = FALSE
  ) +
  geom_text(
    data = MCP_wilcox,
    aes(x = 1.5, y = Inf, label = label),
    inherit.aes = FALSE,
    vjust = 1.4, size = 7 / ggplot2::.pt, family = "Helvetica"
  ) +
  scale_fill_manual(
    values = c("Low_Fiber" = "#B7B9BA", "High_Fiber" = "#275b2e"),
    labels = c("Low_Fiber" = "Low fiber diet", "High_Fiber" = "Standard chow")
  ) +
  facet_wrap(~ Cell, nrow = 1, scales = "free_y") +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.2))) +
  labs(x = NULL, y = "mMCP score (log2)", fill = NULL) +
  theme_publication +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.ticks.length = unit(2, "pt"),
    legend.key.size = unit(8, "pt"),
    plot.margin = margin(4, 4, 4, 4),
    panel.widths = unit(rep(68, 3), "pt"),
    panel.spacing = unit(12, "pt")
  )

ggsave(
  here("output", "figures", "MCP_Tumor_by_Diet.pdf"),
  width = 120, height = 40, units = "mm",
  device = cairo_pdf
)
