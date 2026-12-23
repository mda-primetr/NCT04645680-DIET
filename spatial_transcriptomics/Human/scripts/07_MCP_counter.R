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
# │ MCP counter                                                                    │
# └────────────────────────────────────────────────────────────────────────────────┘

# Extract normalized counts from the WTA object
df_data <- assayDataElement(target_Data_WTA, elt = "q_norm_bgsub")

# Run MCP-counter using HUGO gene symbols
MCP <- MCPcounter.estimate(df_data, featuresType = "HUGO_symbols")

# Add 1 to MCP scores and log2 transform
MCP <- log2(MCP + 1)

# Merge metadata
df_MCP <- as.data.frame(t(MCP)) %>%
    mutate(
        Arm = factor(pData(target_Data_WTA)$Arm, levels = c("Control", "Fiber")),
        Timepoint = factor(pData(target_Data_WTA)$Timepoint, levels = c("Pre", "Post")),
        # Combined Arm x Timepoint
        Arm_Timepoint = factor(paste(Arm, Timepoint, sep = "_"), levels = c(
            "Fiber_Pre", "Fiber_Post", "Control_Pre", "Control_Post"
        ))
    )

# Immune cell types of interest
cells <- c("Cytotoxic lymphocytes", "T cells")

# ┌────────────────────────────────────────────────────────────────────────────────┐
# │ Pre vs Post by Arm                                                             │
# └────────────────────────────────────────────────────────────────────────────────┘

# Subset and format data
MCP_R <- df_MCP %>%
    pivot_longer(cols = 1:10, names_to = "Cell", values_to = "MCP_score") %>%
    filter(Cell %in% cells) %>%
    mutate(
      MCP_score = as.numeric(MCP_score),
      Cell = factor(Cell, levels = c("T cells", "Cytotoxic lymphocytes")))

# Boxplot of MCP scores by arm and timepoint
ggplot(MCP_R, aes(
    x = Arm_Timepoint,
    y = MCP_score, fill = Arm
)) +
    geom_boxplot(
        alpha = 0.8, width = 0.5, outlier.shape = NA,
        color = "black", linewidth = line_width
    ) +
    geom_dotplot(
        dotsize = 1.2, binaxis = "y", stackdir = "center",
        stroke = 0.5 * 96 / 72,
        show.legend = FALSE
    ) +
    scale_fill_manual(
      values = c("Control" = "#A3BF4B", "Fiber" = "#275b2e"),
      labels = c("Control (20 g/d)", "High Fiber (30 g/d)")) +
    scale_x_discrete(labels = ~ ifelse(str_detect(.x, "Pre"), "Pre", "Post")) +
    facet_wrap(~Cell, ncol = 1, scales = "free",
    labeller = labeller(Cell = label_wrap_gen(30))) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.2))) +
    labs(x = NULL, y = "MCP score per ROI (log2)", fill = NULL) +
    theme_publication +
    theme(
        axis.ticks.x = element_blank(),
        axis.ticks.length = unit(2, "pt"),
        legend.position = "bottom",
        legend.direction = "vertical",
        legend.justification = "left",
        legend.location = "plot",
        panel.spacing = unit(4, "pt")
    )

ggsave(here("output", "figures", "MCP_R_Pre_Post_by_Arm.pdf"),
    width = 94/72, height = 208/72,
    device = cairo_pdf
)
