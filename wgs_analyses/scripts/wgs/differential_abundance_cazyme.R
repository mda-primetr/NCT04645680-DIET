# Load libraries
library(tidyverse)
library(phyloseq)

# Load phyloseq object
physeq <- readRDS("data/phyloseq_unrarefied.rds")

# Extract metadata
metadata <- physeq %>%
  sample_data() %>%
  data.frame()

# Load cazy file as data frame
cazy_df <- read.csv("data/cazy_matrix.csv.gz") %>%
  drop_na(cazy) %>%
  group_by(cazy, cazy_desc) %>%
  summarise(across(starts_with("Sample"), sum, na.rm = T), .groups = "drop") %>%
  dplyr::select(cazy, cazy_desc, all_of(intersect(colnames(.), metadata$sample))
  )

# Create matrix of cazy's and prepare for maaslin
cazy_matrix <- cazy_df %>%
  dplyr::select(-cazy_desc) %>%
  column_to_rownames("cazy")

# Settings ----
tp_levels   <- c("SCRN", "RI", "MOI", "EOI")
arm_levels  <- c("Control", "High fiber")   # first level = reference
resp_levels <- c("NR", "R")                  # first level = reference

# MaAsLin2 (LM, TSS + LOG for normalized CAZy values)
maaslin_prev  <- 0.3
maaslin_abund <- 0

# Spurious p filter (applied after the model, BH recomputed)
drop_spurious <- FALSE
spurious_p    <- 1e-6

# Caching
rerun_maaslin <- FALSE

out_root     <- "output/cazy/differential_abundance"
maaslin_root <- "output/maaslin/cazy"

# Build cazy phyloseq ----
# Safe feature IDs so MaAsLin2 doesn't rename CAZy families (e.g. "GH13_1", "GT2+CBM")
feat_map <- cazy_df %>%
  dplyr::select(cazy, cazy_desc) %>%
  mutate(feature_id = sprintf("cazy_%04d", row_number()))

cazy_counts <- as.matrix(cazy_matrix[feat_map$cazy, ])
rownames(cazy_counts) <- feat_map$feature_id

rownames(metadata) <- metadata$sample
meta_cazy <- metadata[colnames(cazy_counts), ] %>%
  mutate(timepoint_sub = factor(timepoint_sub, levels = tp_levels),
         arm           = factor(arm, levels = arm_levels),
         response      = factor(response, levels = resp_levels),
         patient       = factor(patient))

tax_cazy <- feat_map %>%
  column_to_rownames("feature_id") %>%
  as.matrix()

physeq_cazy <- phyloseq(otu_table(cazy_counts, taxa_are_rows = TRUE),
                        sample_data(meta_cazy),
                        tax_table(tax_cazy))

# Load modeling library
library(Maaslin2)

# Helpers ----
add_cazy_info <- function(res) {
  res %>%
    left_join(feat_map, by = c("feature" = "feature_id")) %>%
    relocate(cazy, cazy_desc, .after = feature)
}

clean_results <- function(res) {
  if (drop_spurious) res <- res %>% filter(is.na(pval) | pval >= spurious_p)
  res %>%
    mutate(qval = p.adjust(pval, method = "BH")) %>%
    arrange(pval)
}

enough_samples <- function(md, var, min_n = 2) {
  n <- table(droplevels(md[[var]]))
  length(n) == 2 && all(n >= min_n)
}

# Run MaAsLin2 (cached) and return tidy results
run_maaslin <- function(ps_sub, smd, out_dir, fixed, ref_level, random = NULL) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  res_file <- file.path(out_dir, "all_results.tsv")
  
  if (!file.exists(res_file) || rerun_maaslin) {
    input_df <- otu_table(ps_sub) %>%
      as.matrix() %>%
      t() %>%
      data.frame(check.names = FALSE)
    
    Maaslin2(input_data = input_df,
             input_metadata = smd,
             output = out_dir,
             fixed_effects = c(fixed),
             random_effects = random,
             reference = paste0(fixed, ",", ref_level),
             analysis_method = "LM",
             normalization = "TSS",
             transform = "LOG",
             min_prevalence = maaslin_prev,
             min_abundance = maaslin_abund,
             standardize = TRUE,
             plot_heatmap = FALSE,
             plot_scatter = FALSE)
  }
  
  read.table(res_file, sep = "\t", header = TRUE) %>%
    transmute(feature,
              coef,
              se     = stderr,
              pval,
              log2fc = coef,   # MaAsLin2 LOG transform is log2
              method = "MaAsLin2 LM")
}

# Between-group comparison at one timepoint (no random effect) ----
run_between <- function(var, tp) {
  keep   <- meta_cazy$timepoint_sub == tp & !is.na(meta_cazy[[var]])
  ps_sub <- prune_samples(rownames(meta_cazy)[which(keep)], physeq_cazy)
  ps_sub <- prune_taxa(taxa_sums(ps_sub) > 0, ps_sub)
  smd <- data.frame(sample_data(ps_sub))
  if (!enough_samples(smd, var)) {
    message("Skipping ", var, " at ", tp, ": fewer than 2 samples per level")
    return(NULL)
  }
  smd[[var]] <- droplevels(smd[[var]])
  lv <- levels(smd[[var]])
  
  run_maaslin(ps_sub, smd,
              out_dir   = file.path(maaslin_root, paste0(var, "_at_timepoint"), tp),
              fixed     = var,
              ref_level = lv[1]) %>%
    mutate(comparison = paste0(lv[2], "_vs_", lv[1]),
           group      = tp,
           variable   = var,
           n_samples  = nrow(smd)) %>%
    clean_results() %>%
    add_cazy_info()
}

# Timepoint pair within one group (patient random effect) ----
run_within <- function(var, lvl, pair) {
  keep   <- meta_cazy[[var]] %in% lvl & meta_cazy$timepoint_sub %in% pair
  ps_sub <- prune_samples(rownames(meta_cazy)[which(keep)], physeq_cazy)
  ps_sub <- prune_taxa(taxa_sums(ps_sub) > 0, ps_sub)
  smd <- data.frame(sample_data(ps_sub)) %>%
    mutate(timepoint_sub = factor(as.character(timepoint_sub), levels = pair),
           patient       = droplevels(patient))
  if (!enough_samples(smd, "timepoint_sub")) {
    message("Skipping ", lvl, " ", pair[2], " vs ", pair[1], ": fewer than 2 samples per level")
    return(NULL)
  }
  
  run_maaslin(ps_sub, smd,
              out_dir   = file.path(maaslin_root, paste0(var, "_timepoint"),
                                    gsub(" ", "_", lvl), paste0(pair[2], "_vs_", pair[1])),
              fixed     = "timepoint_sub",
              ref_level = pair[1],
              random    = "patient") %>%
    mutate(comparison = paste0(pair[2], "_vs_", pair[1]),
           group      = lvl,
           variable   = var,
           n_samples  = nrow(smd)) %>%
    clean_results() %>%
    add_cazy_info()
}

# Run all comparisons for one grouping variable ----
tp_pairs <- combn(tp_levels, 2, simplify = FALSE)

run_all <- function(var, var_levels) {
  between <- map(tp_levels, ~ run_between(var, .x)) %>%
    set_names(tp_levels) %>%
    compact()
  
  within <- map(var_levels, function(lvl) {
    map(tp_pairs, ~ run_within(var, lvl, .x)) %>%
      set_names(map_chr(tp_pairs, ~ paste0(.x[2], "_vs_", .x[1]))) %>%
      compact()
  }) %>%
    set_names(var_levels)
  
  # Write results
  between_dir <- file.path(out_root, var, paste0(var, "_at_timepoint"))
  within_dir  <- file.path(out_root, var, "timepoint_within_group")
  dir.create(between_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(within_dir,  recursive = TRUE, showWarnings = FALSE)
  
  iwalk(between, ~ write.csv(.x, file.path(between_dir, paste0(.y, ".csv")), row.names = FALSE))
  iwalk(within, function(lst, lvl) {
    iwalk(lst, ~ write.csv(.x, file.path(within_dir,
                                         paste0(gsub(" ", "_", lvl), "_", .y, ".csv")),
                           row.names = FALSE))
  })
  
  all_res <- bind_rows(bind_rows(between), bind_rows(flatten(within)))
  write.csv(all_res, file.path(out_root, var, paste0("all_results_", var, ".csv")), row.names = FALSE)
  
  list(between = between, within = within, all = all_res)
}

# Arm ----
cazy_arm <- run_all("arm", arm_levels)

# Response ----
cazy_resp <- run_all("response", resp_levels)

# Summary of hits ----
bind_rows(cazy_arm$all, cazy_resp$all) %>%
  group_by(variable, method, group, comparison) %>%
  summarise(n_tested = n(),
            n_q05    = sum(qval < 0.05, na.rm = TRUE),
            n_p05    = sum(pval < 0.05, na.rm = TRUE),
            .groups  = "drop") %>%
  print(n = Inf)

# Load results ----
# Reads every saved comparison, attaches the CAZy description from cazy_df,
# and arranges by nominal p value
cazy_desc_df <- cazy_df %>%
  dplyr::select(cazy, cazy_desc)

result_files <- list.files(out_root, pattern = "\\.csv$", recursive = TRUE, full.names = TRUE) %>%
  str_subset("all_results_", negate = TRUE)

cazy_results <- result_files %>%
  set_names(~ .x %>%
              str_remove(paste0("^", out_root, "/")) %>%
              str_remove("\\.csv$") %>%
              str_replace_all("/", "__")) %>%
  map(~ read.csv(.x) %>%
        dplyr::select(-any_of("cazy_desc")) %>%
        left_join(cazy_desc_df, by = "cazy") %>%
        relocate(cazy_desc, .after = cazy) %>%
        arrange(pval))

# Available comparisons
names(cazy_results)

# View results ----
view_res <- function(name) View(cazy_results[[name]], title = name)

# e.g.
view_res("arm__arm_at_timepoint__EOI")
view_res("response__timepoint_within_group__R_EOI_vs_SCRN")

# Or open all of them
iwalk(cazy_results, ~ View(.x, title = .y))


# Extract all the significant hits
p_cutoff <- 0.05

cazy_sig <- cazy_results %>%
  bind_rows(.id = "result_name") %>%
  filter(pval < p_cutoff) %>%
  arrange(variable, group, comparison, pval)

View(cazy_sig)








# Volcano plots ----
library(ggrepel)

# Palettes
arm_pal  <- c("Control" = "#a3c14a", "High fiber" = "#2c5e2e")
resp_pal <- c("NR" = "#ee3254", "R" = "#005492")
# Okabe-Ito blue and vermillion (color-blind friendly) for the timepoint comparisons
time_pal <- c("SCRN" = "#0072B2", "EOI" = "#D55E00")

# Display parameters
y_cap      <- 10            # y axis ceiling in -log10 units; features above it drawn as triangles
y_max      <- y_cap * 1.5   # axis extended only when capped features exist
fig_width  <- 11
fig_height <- 7.2
label_size <- 3

fig_root <- "output/figures/cazy/differential_abundance"

# Comparisons to plot
volcano_configs <- list(
  arm_EOI = list(result = "arm__arm_at_timepoint__EOI",
                 levels = arm_levels, pal = arm_pal, legend = "Arm",
                 folder = "arm_comparisons",
                 title  = "High fiber vs Control at EOI"),
  response_EOI = list(result = "response__response_at_timepoint__EOI",
                      levels = resp_levels, pal = resp_pal, legend = "Response",
                      folder = "response_comparisons",
                      title  = "R vs NR at EOI"),
  Control_SCRN_vs_EOI = list(result = "arm__timepoint_within_group__Control_EOI_vs_SCRN",
                             levels = c("SCRN", "EOI"), pal = time_pal, legend = "Timepoint",
                             folder = "timepoint_comparisons",
                             title  = "EOI vs SCRN within Control arm"),
  HighFiber_SCRN_vs_EOI = list(result = "arm__timepoint_within_group__High_fiber_EOI_vs_SCRN",
                               levels = c("SCRN", "EOI"), pal = time_pal, legend = "Timepoint",
                               folder = "timepoint_comparisons",
                               title  = "EOI vs SCRN within High fiber arm"),
  R_SCRN_vs_EOI = list(result = "response__timepoint_within_group__R_EOI_vs_SCRN",
                       levels = c("SCRN", "EOI"), pal = time_pal, legend = "Timepoint",
                       folder = "timepoint_comparisons",
                       title  = "EOI vs SCRN within R"),
  NR_SCRN_vs_EOI = list(result = "response__timepoint_within_group__NR_EOI_vs_SCRN",
                        levels = c("SCRN", "EOI"), pal = time_pal, legend = "Timepoint",
                        folder = "timepoint_comparisons",
                        title  = "EOI vs SCRN within NR")
)

## Function: build one volcano plot for a given significance column ("pval" or "qval")
make_volcano <- function(df, cfg, sig_col = c("pval", "qval")) {
  
  sig_col <- match.arg(sig_col)
  sig_lab <- if (sig_col == "pval") "p" else "q"
  
  ref_level  <- cfg$levels[1]
  comp_level <- cfg$levels[2]
  pal <- c(cfg$pal[c(ref_level, comp_level)], "difference not sig." = "grey70")
  
  df_plot <- df %>%
    mutate(
      sig_val  = .data[[sig_col]],
      neglog10 = -log10(sig_val),
      capped   = neglog10 > y_cap,
      y_plot   = pmin(neglog10, y_cap),
      label    = case_when(sig_val > 0.05 ~ NA, sig_val < 0.05 ~ paste0(cazy, " (", cazy_desc, ")")),
      group = factor(
        case_when(
          coef < 0 & sig_val < 0.05 ~ ref_level,
          coef > 0 & sig_val < 0.05 ~ comp_level,
          sig_val > 0.05 ~ "difference not sig."
        ),
        levels = c(ref_level, comp_level, "difference not sig.")
      )
    )
  
  any_capped <- any(df_plot$capped, na.rm = TRUE)
  
  p <- df_plot %>%
    ggplot(aes(x = log2fc, y = y_plot, label = label, color = group, shape = capped)) +
    geom_point(size = 1.5, alpha = 0.5) +
    geom_hline(yintercept = -log10(0.05), col = "black", alpha = 0.4) +
    geom_vline(xintercept = 0, color = "black", linetype = "dashed", alpha = 0.5) +
    geom_text_repel(data = ~ filter(.x, !is.na(label)),
                    max.overlaps = Inf, size = label_size, force = 100,
                    show.legend = FALSE, segment.alpha = 0.3) +
    scale_color_manual(values = pal, drop = FALSE) +
    scale_shape_manual(values = c("FALSE" = 16, "TRUE" = 17),
                       breaks = "TRUE",
                       labels = paste0(sig_lab, " < 1e-", y_cap, " (shown at axis limit)"),
                       name = NULL) +
    guides(color = guide_legend(title = cfg$legend, order = 1)) +
    theme_classic() +
    xlab("log2FC") +
    ylab(paste0("-log10(", sig_lab, ")")) +
    ggtitle(cfg$title)
  
  if (any_capped) {
    p <- p + scale_y_continuous(limits = c(0, y_max), breaks = pretty(c(0, y_cap)))
  } else {
    p <- p + guides(shape = "none")
  }
  
  p
}

volcano_plots <- list()
graphics.off()   # close any device left open by a failed save

for (config_name in names(volcano_configs)) {
  
  cfg <- volcano_configs[[config_name]]
  df  <- cazy_results[[cfg$result]]
  
  if (is.null(df)) {
    message("Skipping ", config_name, ": ", cfg$result, " not found in cazy_results")
    next
  }
  
  for (sig_col in c("pval", "qval")) {
    out_dir <- file.path(fig_root, cfg$folder, sig_col)
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    
    volc_plot <- make_volcano(df, cfg, sig_col)
    volcano_plots[[sig_col]][[config_name]] <- volc_plot
    
    out_file <- file.path(out_dir, paste0(config_name, "_volcano.pdf"))
    tryCatch(
      ggsave(out_file, volc_plot, height = fig_height, width = fig_width),
      error = function(e) {
        graphics.off()
        message("Failed to save ", out_file, ": ", conditionMessage(e))
      }
    )
  }
}

volcano_plots
             