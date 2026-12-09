library(phyloseq)
library(microViz)
library(dplyr)
library(tibble)
library(ggplot2)
library(ggrepel)
library(Maaslin2)
library(ANCOMBC)

# Load unrarefied phyloseq object, glommed to species ----
# (MaAsLin2 and ANCOM-BC2 both expect raw/unrarefied counts)
physeq_unrare <- readRDS("data/phyloseq_unrarefied.rds") %>%
  tax_glom(taxrank = "species")

tax_df <- physeq_unrare %>%
  tax_table() %>%
  data.frame() %>%
  rownames_to_column("feature")


## Label layer helper: one column of labels on the left or right ----
label_layer <- function(dat, side, x_min, x_max, span) {
  if (nrow(dat) == 0) return(NULL)
  target <- if (side == "right") x_max + 0.08 * span else x_min - 0.08 * span
  geom_text_repel(data = dat,
                  nudge_x = target - dat$log2fc,
                  direction = "y",
                  hjust = if (side == "right") 0 else 1,
                  size = 3, box.padding = 0.15, min.segment.length = 0,
                  segment.size = 0.25, segment.alpha = 0.4,
                  max.overlaps = Inf, seed = 1, show.legend = FALSE)
}

# Arm comparison at EOI ----


arm_pal <- c("Control" = '#a3c14a',
             "High fiber" = '#2c5e2e',
             "difference not sig." = "grey70")

prv_cut_val <- 0.2
lib_cut_val <- 0

## Run ANCOM-BC2  ----


ps_sub <- physeq_unrare %>%
  ps_filter(timepoint_sub == "EOI") %>%
  ps_mutate(arm = factor(arm, levels = c("Control", "High fiber")))

ancombc_out <- ancombc2(
  data         = ps_sub,
  tax_level    = NULL,
  fix_formula  = "arm",
  rand_formula = NULL,
  p_adj_method = "BH",
  prv_cut      = prv_cut_val,
  lib_cut      = lib_cut_val,
  group        = "arm",
  struc_zero   = FALSE,
  neg_lb       = FALSE,
  alpha        = 0.05,
  n_cl         = 4,
  verbose      = FALSE
)

dir.create("output/ancombc2", recursive = TRUE, showWarnings = FALSE)
saveRDS(ancombc_out, "output/ancombc2/arm_eoi_ancombc2_results.rds")

## Pull results, annotate ----
arm_eoi_results <- ancombc_out$res %>%
  dplyr::select(feature = taxon,
                coef    = starts_with("lfc_arm"),
                se      = starts_with("se_arm"),
                pval    = starts_with("p_arm"),
                qval    = starts_with("q_arm"),
                passed_ss = starts_with("passed_ss_arm")) %>%
  mutate(log2fc = coef / log(2),      # ANCOM-BC2 lfc is natural log
         timepoint = "EOI") %>%
  left_join(tax_df, by = "feature")

## Volcano plot ----
sig_var <- "qval"
sig_cut <- 0.05
y_lab   <- ifelse(sig_var == "qval", "-log10(q-value)", "-log10(p-value)")

df_plot <- arm_eoi_results %>%
  mutate(
    sig = .data[[sig_var]] < sig_cut,
    label = ifelse(sig %in% TRUE, species, NA),
    group = factor(
      case_when(
        coef < 0 & sig ~ "Control",
        coef > 0 & sig ~ "High fiber",
        TRUE           ~ "difference not sig."
      ),
      levels = c("Control", "High fiber", "difference not sig.")
    )
  )

x_min <- min(df_plot$log2fc, na.rm = TRUE)
x_max <- max(df_plot$log2fc, na.rm = TRUE)
span  <- x_max - x_min

lab_pos <- df_plot %>% filter(!is.na(label), coef > 0)
lab_neg <- df_plot %>% filter(!is.na(label), coef < 0)

y_int <- if (sig_var == "qval") {
  -log10(sig_cut)
} else if (any(df_plot$sig, na.rm = TRUE)) {
  -log10(max(df_plot$pval[df_plot$sig], na.rm = TRUE))
} else NA

arm_eoi_volcano <- df_plot %>%
  ggplot(aes(x = log2fc, y = -log10(.data[[sig_var]]), label = label, color = group)) +
  geom_point(size = 1, alpha = 0.4) +
  geom_hline(yintercept = y_int, color = "black", linetype = "dotted", alpha = 0.5) +
  geom_vline(xintercept = 0, color = "black", linetype = "dashed", alpha = 0.5) +
  geom_text_repel(data = lab_pos,
                  nudge_x = (x_max + 0.08 * span) - lab_pos$log2fc,
                  direction = "y", hjust = 0, size = 3,
                  box.padding = 0.15, min.segment.length = 0,
                  segment.size = 0.25, segment.alpha = 0.4,
                  max.overlaps = Inf, seed = 1, show.legend = FALSE) +
  geom_text_repel(data = lab_neg,
                  nudge_x = (x_min - 0.08 * span) - lab_neg$log2fc,
                  direction = "y", hjust = 1, size = 3,
                  box.padding = 0.15, min.segment.length = 0,
                  segment.size = 0.25, segment.alpha = 0.4,
                  max.overlaps = Inf, seed = 1, show.legend = FALSE) +
  coord_cartesian(xlim = c(x_min - 0.45 * span, x_max + 0.45 * span), clip = "off") +
  theme_classic() +
  scale_color_manual(values = arm_pal, drop = FALSE) +
  guides(color = guide_legend(title = "Arm")) +
  labs(y = y_lab,
       caption = paste0("Prevalence cutoff: ", prv_cut_val * 100,
                        "% of samples | Library size cutoff: ", lib_cut_val,
                        " reads | ", nrow(df_plot), " taxa tested")) +
  ggtitle("EOI Control vs High fiber (ANCOM-BC2)")

arm_eoi_volcano



# SCRN vs EOI within arms ----

## Helper: subset phyloseq to two timepoint_sub levels within one arm and format for maaslin
prep_maaslin_inputs <- function(physeq, timepoint_levels, arm_level) {
  ps_sub <- physeq %>%
    ps_filter(timepoint_sub %in% timepoint_levels,
              arm == arm_level) %>%
    ps_mutate(timepoint_sub = factor(timepoint_sub, levels = timepoint_levels))
  
  metadata_sub <- ps_sub %>%
    sample_data() %>%
    data.frame()
  
  otu_sub <- ps_sub %>%
    otu_table() %>%
    as.data.frame(check.names = FALSE)
  
  if (!taxa_are_rows(ps_sub)) {
    otu_sub <- t(otu_sub) %>% as.data.frame(check.names = FALSE)
  }
  
  list(otu = otu_sub, metadata = metadata_sub)
}

## Per-comparison prevalence/abundance cutoffs ----
prevalence_cutoffs <- c(
  SCRN_vs_EOI__Control   = 0.3,
  SCRN_vs_EOI__HighFiber = 0.2
)

abundance_cutoffs <- c(
  SCRN_vs_EOI__Control   = 400,
  SCRN_vs_EOI__HighFiber = 1
)

maaslin_configs <- list(
  
  SCRN_vs_EOI__Control = list(
    timepoint_levels = c("SCRN", "EOI"),
    arm_level        = "Control",
    output           = "output/maaslin/SCRN_vs_EOI_control",
    params = list(
      fixed_effects   = "timepoint_sub",
      random_effects  = "patient",
      analysis_method = "NEGBIN",
      normalization   = "TMM",
      transform       = "NONE",
      standardize     = TRUE,
      min_prevalence  = prevalence_cutoffs[["SCRN_vs_EOI__Control"]],
      min_abundance   = abundance_cutoffs[["SCRN_vs_EOI__Control"]],
      plot_scatter    = FALSE,
      cores           = 25
    )
  ),
  
  SCRN_vs_EOI__HighFiber = list(
    timepoint_levels = c("SCRN", "EOI"),
    arm_level        = "High fiber",
    output           = "output/maaslin/SCRN_vs_EOI_highfiber",
    params = list(
      fixed_effects   = "timepoint_sub",
      random_effects  = "patient",
      analysis_method = "NEGBIN",
      normalization   = "TMM",
      transform       = "NONE",
      standardize     = TRUE,
      min_prevalence  = prevalence_cutoffs[["SCRN_vs_EOI__HighFiber"]],
      min_abundance   = abundance_cutoffs[["SCRN_vs_EOI__HighFiber"]],
      plot_scatter    = FALSE,
      cores           = 25
    )
  )
)

## Function: run one MaAsLin2 comparison ----
run_maaslin_comparison <- function(config_name, cfg, physeq) {
  
  message("Running: ", config_name)
  
  inputs <- prep_maaslin_inputs(physeq, cfg$timepoint_levels, cfg$arm_level)
  
  dir.create(cfg$output, recursive = TRUE, showWarnings = FALSE)
  
  fit <- do.call(Maaslin2, c(
    list(input_data     = inputs$otu,
         input_metadata = inputs$metadata,
         output         = cfg$output),
    cfg$params
  ))
  
  fit
}

## Run both configs ----
maaslin_results <- list()

for (config_name in names(maaslin_configs)) {
  maaslin_results[[config_name]] <- run_maaslin_comparison(
    config_name = config_name,
    cfg         = maaslin_configs[[config_name]],
    physeq      = physeq_unrare
  )
}

## Read results back in, clean feature IDs, and join species names ----
maaslin_results_annotated <- list()

for (config_name in names(maaslin_configs)) {
  
  cfg <- maaslin_configs[[config_name]]
  
  maaslin_df <- read.table(file.path(cfg$output, "all_results.tsv"),
                           sep = "\t", header = TRUE) %>%
    mutate(feature = sub("^X", "", feature),
           log2fc = log2(exp(coef))) %>%
    left_join(tax_df, by = "feature") %>%
    mutate(comparison = config_name)
  
  maaslin_results_annotated[[config_name]] <- maaslin_df
}

maaslin_results_combined <- bind_rows(maaslin_results_annotated)

## Palette: one pair of directional colors for this comparison type ----
comparison_pals <- list(
  SCRN_vs_EOI = c("SCRN" = "#2166AC", "EOI" = "#B22222", "difference not sig." = "grey70")
)

# Helper to pull the comparison "type" (drop the arm suffix) from a config name
get_comparison_type <- function(config_name) {
  sub("__(Control|HighFiber)$", "", config_name)
}

## Build volcano plots for both comparisons ----
scrn_eoi_volc_plots <- list()

for (config_name in names(maaslin_results_annotated)) {
  
  df  <- maaslin_results_annotated[[config_name]]
  cfg <- maaslin_configs[[config_name]]
  comparison_type <- get_comparison_type(config_name)
  
  ref_level  <- cfg$timepoint_levels[1]
  comp_level <- cfg$timepoint_levels[2]
  
  df_plot <- df %>%
    mutate(
      sig   = pval < 0.05,
      label = ifelse(sig %in% TRUE, species, NA),
      group = factor(
        case_when(
          coef < 0 & sig ~ ref_level,
          coef > 0 & sig ~ comp_level,
          TRUE           ~ "difference not sig."
        ),
        levels = c(ref_level, comp_level, "difference not sig.")
      )
    )
  
  pal <- comparison_pals[[comparison_type]]
  
  x_min <- min(df_plot$log2fc, na.rm = TRUE)
  x_max <- max(df_plot$log2fc, na.rm = TRUE)
  span  <- x_max - x_min
  
  lab_pos <- df_plot %>% filter(!is.na(label), coef > 0)
  lab_neg <- df_plot %>% filter(!is.na(label), coef < 0)
  
  volc_plot <- df_plot %>%
    ggplot(aes(x = log2fc, y = -log10(pval), label = label, color = group)) +
    geom_point(size = 1, alpha = 0.3, na.rm = TRUE) +
    geom_hline(yintercept = -log10(0.05), col = "red", alpha = 0.3) +
    geom_vline(xintercept = 0, color = "black", linetype = "dashed", alpha = 0.5) +
    label_layer(lab_pos, "right", x_min, x_max, span) +
    label_layer(lab_neg, "left",  x_min, x_max, span) +
    coord_cartesian(xlim = c(x_min - 0.45 * span, x_max + 0.45 * span), clip = "off") +
    theme_classic() +
    scale_color_manual(values = pal, drop = FALSE) +
    guides(color = guide_legend(title = "Timepoint")) +
    labs(caption = paste0("Prevalence cutoff: ", cfg$params$min_prevalence * 100,
                          "% of samples | Abundance cutoff: ", cfg$params$min_abundance,
                          " | ", nrow(df_plot), " taxa tested")) +
    ggtitle(gsub("_", " ", config_name))
  
  scrn_eoi_volc_plots[[config_name]] <- volc_plot
}

scrn_eoi_volc_plots

# Save session info

# Save session info
writeLines(capture.output(sessionInfo()), "output/session_info/differential_abundance_sessionInfo.txt")


# Uncomment to save plots ----

# fig_output_dir <- "output/figures/differential_abundance"
# dir.create(fig_output_dir, recursive = TRUE, showWarnings = FALSE)
# 
# ggsave(file.path(fig_output_dir, "arm_ancombc2_EOI_volcano.pdf"),
#        arm_eoi_volcano, width = 8, height = 6, dpi = 300)
# 
# for (config_name in names(scrn_eoi_volc_plots)) {
#   ggsave(file.path(fig_output_dir, paste0(config_name, "_volcano.pdf")),
#          scrn_eoi_volc_plots[[config_name]], width = 8, height = 6, dpi = 300)
# }