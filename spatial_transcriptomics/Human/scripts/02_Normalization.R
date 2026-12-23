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
    "target_Data_WTA_post_QC.RDS"
))

# Random seed for reproducibility
set.seed(42)

# ┌────────────────────────────────────────────────────────────────────────────────┐
# │Normalization QC                                                                │
# └────────────────────────────────────────────────────────────────────────────────┘

ann_of_interest <- "Group"

# Calculate Q3 and background statistics for each ROI
Stat_data <-
    data.frame(
        row.names = colnames(exprs(target_Data_WTA)),
        ROI = colnames(exprs(target_Data_WTA)),
        Annotation = pData(target_Data_WTA)[, ann_of_interest],
        Q3 = unlist(apply(exprs(target_Data_WTA), 2,
            quantile, 0.75,
            na.rm = TRUE
        )),
        NegProbe = exprs(target_Data_WTA)["NegProbe-WTX", ]
    )

Stat_data_m <- Stat_data %>%
    pivot_longer(cols = c("Q3", "NegProbe"), names_to = "Statistic", values_to = "Value")

# Plot Q3 and background histograms
ggplot(
    Stat_data_m,
    aes(x = Value, fill = Statistic)
) +
    geom_histogram(bins = 40, alpha = 0.8) +
    theme_bw(base_size = 12) +
    theme(
        legend.key.size = unit(0.3, "cm"), panel.grid.major = element_blank(),
        panel.grid.minor = element_blank()
    ) +
    scale_x_continuous(trans = "log2") +
    scale_fill_brewer(palette = 3, type = "qual") +
    labs(x = "Counts", y = "ROI, #") +
    facet_wrap(~Annotation, nrow = 3)

# Color palette
colors_6 <- c(
    "#E41A1C", "#377EB8", "#4DAF4A", "#984EA3", "#ff8000d3",
    "gold1", "deeppink2"
)

# Plot Q3 against Background
ggplot(
    Stat_data,
    aes(x = NegProbe, y = Q3, color = Annotation)
) +
    geom_abline(intercept = 0, slope = 1, lty = "dashed", color = "darkgray") +
    geom_point(alpha = 0.8) +
    theme_bw(base_size = 12) +
    theme(
        legend.key.size = unit(0.3, "cm"), panel.grid.major = element_blank(),
        panel.grid.minor = element_blank()
    ) +
    scale_color_manual(values = colors_6) +
    scale_x_continuous(trans = "log2") +
    scale_y_continuous(trans = "log2") +
    labs(x = "Negative Probe GeoMean", y = "Q3 Value")

# Plot Signal:Background
ggplot(Stat_data, aes(x = Q3 / NegProbe, fill = Annotation)) +
    geom_histogram(bins = 50, alpha = 0.8) +
    theme_bw(base_size = 12) +
    theme(
        legend.key.size = unit(0.3, "cm"), panel.grid.major = element_blank(),
        panel.grid.minor = element_blank()
    ) +
    scale_fill_manual(values = colors_6) +
    facet_wrap(~Annotation, nrow = 4) +
    labs(x = "Signal:Background", y = "ROI, #", fill = "Compartment")

# Plot Signal:Background against Background
ggplot(
    Stat_data,
    aes(x = NegProbe, y = Q3 / NegProbe, color = Annotation)
) +
    geom_hline(yintercept = 1, lty = "dashed", color = "darkgray") +
    geom_point(alpha = 0.8) +
    theme_bw(base_size = 9) +
    theme(
        legend.key.size = unit(0.3, "cm"), panel.grid.major = element_blank(),
        panel.grid.minor = element_blank()
    ) +
    scale_color_manual(values = colors_6) +
    scale_x_continuous(trans = "log2") +
    scale_y_continuous(trans = "log2") +
    labs(
        x = "Negative Probe GeoMean", y = "Q3/NegProbe",
        color = "Compartment"
    )

# ┌────────────────────────────────────────────────────────────────────────────────┐
# │ WTA normalization                                                              │
# └────────────────────────────────────────────────────────────────────────────────┘

# Subtract background to account for signal:noise discrepancies
target_Data_WTA <- GeomxTools::normalize(target_Data_WTA,
    norm_method = "subtractBackground",
    fromElt = "exprs",
    toElt = "bgsub"
)

# Q3 normalization with Q3 factors recalculated from background-subtracted counts
bgsub_q3 <- apply(assayDataElement(target_Data_WTA, "bgsub"), 2,
    quantile, probs = .75, na.rm = TRUE)
assayDataElement(target_Data_WTA, "q_norm_bgsub") <- sweep(
    assayDataElement(target_Data_WTA, "bgsub"), 2,
    bgsub_q3 / exp(mean(log(bgsub_q3))), "/"
)

# Create new assay slot for Q3 norm with background subtraction + 1
assayDataElement(object = target_Data_WTA, elt = "q_norm_bgsub_1") <- assayDataElement(
    object =
        target_Data_WTA, elt = "q_norm_bgsub"
)

# Add 1 to all values
assayDataElement(target_Data_WTA, "q_norm_bgsub_1") <- assayDataElement(
    target_Data_WTA,
    "q_norm_bgsub"
) + 1

# ┌────────────────────────────────────────────────────────────────────────────────┐
# │ Save object                                                                   │
# └────────────────────────────────────────────────────────────────────────────────┘

# WTA
saveRDS(target_Data_WTA, here::here(
    "output", "processed_data", "target_Data_WTA_norm.RDS"
))
