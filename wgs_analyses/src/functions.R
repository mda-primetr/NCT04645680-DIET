# Helper functions for create_heatmap()
library(grid)

# One-sided color scale: white at clr = 0 up to dark red at lim. Values outside are clipped

# Asymmetric diverging scale: blue from lo to 0, white at 0, red from 0 to lim. Values outside are clipped
clr_col_fun <- function(lim, lo = 0) {
  pos <- rev(hcl.colors(9, "Reds 3"))                  # light to dark red, 0 to lim
  if (lo >= 0) return(circlize::colorRamp2(seq(0, lim, length.out = 9), pos))
  neg <- hcl.colors(5, "Blues 3")                      # dark to light blue, lo to 0
  breaks <- c(seq(lo, 0, length.out = 5)[-5], seq(0, lim, length.out = 9))
  circlize::colorRamp2(breaks, c(neg[-5], pos))
}

heatmap_width_in <- function(ht, row_name_size = 20, n_groups, cell_mm = 8, gap_mm = 8,
                             prev_w_mm = 30, pad_mm = NULL) {
  if (is.null(pad_mm)) pad_mm <- prev_w_mm + 55
  pdf(NULL)
  lab_w <- convertWidth(
    grobWidth(textGrob(rownames(ht@matrix), gp = gpar(fontsize = row_name_size, fontface = "italic"))),
    "mm", valueOnly = TRUE)
  dev.off()
  (lab_w + cell_mm * ncol(ht@matrix) + gap_mm * (n_groups - 1) + pad_mm) / 25.4
}



# Function to generate a CLR heatmap with phyloseq, optional maaslin2 output or limma/DE results ----
# Without maaslin_output or de_res: descriptive heatmap of raw CLR values, showing the top_n taxa.
# With maaslin_output: filtered by qval / log2fc and split by direction of effect.
# With de_res: same layout as maaslin mode, using a results table with columns taxon, pvalue, padj and an
# effect size column (log2FoldChange by default). Features are used as is (no agglomeration).
# value_type "log2cpm" plots row z-scores of log2(CPM + 1); "presence" plots detected / not detected;
# "logintensity" plots row z-scores of log2(raw intensity), for metabolomics.
# Requires: phyloseq, microbiome, ComplexHeatmap, circlize, gridtext, dplyr, tibble, readr, clr_col_fun()
#
# @param phyloseq_obj phyloseq object. Should be UNRAREFIED (raw counts or raw intensities). In de_res mode,
# prune it to the samples used in the model first
# @param maaslin_output path to maaslin2 all_results.tsv. NULL gives the descriptive heatmap
# @param taxa_level any rank name in tax_table(phyloseq_obj). A value that is not a rank name is treated as
# the feature level. In de_res mode the feature level is always used and taxa_level can be left NULL
# @param group_var grouping variable, used to split the columns
# @param group_var_order order of the groups left to right. In maaslin and de_res modes it must be 2 groups,
# and the first is the reference
# @param de_res data frame of results (one contrast) with columns taxon, pvalue, padj and effect_col.
# NULL (default) disables DE mode
# @param de_cutoff de_res mode only, cutoff applied to de_cutoff_col (Inf keeps everything)
# @param de_cutoff_col de_res mode only, "padj" or "pvalue". Chooses which hits are included
# @param effect_col de_res mode only, column holding the effect size ("log2FoldChange" or "log_odds")
# @param effect_label de_res mode only, label for the effect size columns
# @param value_type de_res mode only, "log2cpm", "presence" or "logintensity"
# @param balance_dir de_res mode only, TRUE takes up to ceiling(top_n / 2) per direction of effect and
# fills the rest from the other hits. FALSE takes the top_n smallest p-values overall
# @param top_n_dir de_res mode only, length 2 vector c(n for the first/reference group, n for the second
# group): the number of smallest p-values kept in each direction. Inf keeps all. Overrides top_n
# @param show_prev de_res mode only, FALSE drops the prevalence bar column
# @param label_col name of a tax_table column used for row labels. Missing, empty or "NO_NAME" labels fall
# back to the feature ID. NULL uses the default labels
# @param label_wrap maximum characters per line in row labels. NULL (default) does not wrap
# @param cluster_columns TRUE clusters samples within each group. NULL (default) means FALSE in de_res
# mode and TRUE otherwise
# @param ha_column_df dataframe for the top annotation, one row per sample
# @param group_color_pal_list named list of color palettes for the top annotation
# @param min_prev maaslin mode only, minimum fraction of samples in which a taxon is non-zero
# @param top_n number of taxa to plot. NULL keeps all
# @param row_anno_ranks ranks shown as left row annotations. NULL (default) shows none
# @param qval_cutoff maaslin mode only, adjusted p-value cutoff
# @param log2fc_cutoff maaslin and de_res modes, absolute effect size cutoff
# @param clr_lim upper color limit. NULL uses the 98th percentile of the plotted values
# @param clr_lo lower color limit. NULL uses the 2nd percentile of the plotted values, capped at 0
# @param row_name_size font size of the row labels
# @param panel TRUE hides legends and the top annotation name, for use inside create_heatmap_panels()
# @param min_group_n groups with fewer samples than this are dropped. Use 0 to keep every group
# @param rank_by how top_n taxa are chosen in non-maaslin mode: "prevalence", "abundance", or "both"
# @param cell_mm width of each sample column in mm
# @param gap_mm gap between groups in mm
# @param row_mm height of each taxon row in mm
# @param prev_w_mm width of the prevalence bar panel in mm
# @param fc_w_mm width of the effect size bar panel in mm

create_heatmap <- function(phyloseq_obj, maaslin_output = NULL, taxa_level = NULL, group_var, group_var_order = NULL,
                           de_res = NULL, de_cutoff = 0.05, de_cutoff_col = "padj",
                           effect_col = "log2FoldChange", effect_label = "Log2FC",
                           value_type = "log2cpm", balance_dir = TRUE, top_n_dir = NULL, show_prev = TRUE,
                           label_col = NULL, label_wrap = NULL, cluster_columns = NULL,
                           ha_column_df = NULL, group_color_pal_list = NULL,
                           min_prev = 0.30, top_n = 25, row_anno_ranks = NULL,
                           qval_cutoff = 0.25, log2fc_cutoff = 2,
                           clr_lim = NULL, clr_lo = NULL, row_name_size = 20, panel = FALSE,
                           min_group_n = 5, rank_by = "both", cell_mm = 8, gap_mm = 8,
                           row_mm = 8, prev_w_mm = 30, fc_w_mm = 30,
                           sub_var = NULL, sub_levels = NULL, sub_gap_mm = 0) {
  rank_by <- match.arg(rank_by, c("prevalence", "abundance", "both"))
  de_cutoff_col <- match.arg(de_cutoff_col, c("padj", "pvalue"))
  value_type <- match.arg(value_type, c("log2cpm", "presence", "logintensity"))
  use_de      <- !is.null(de_res)
  use_maaslin <- !is.null(maaslin_output) || use_de
  use_presence <- use_de && value_type == "presence"
  if (is.null(cluster_columns)) cluster_columns <- !use_de
  
  rank_all <- phyloseq::rank_names(phyloseq_obj)
  match_rank <- function(x) rank_all[match(tolower(x), tolower(rank_all))]
  strip_prefix <- function(x) gsub("^[A-Za-z]__", "", as.character(x))
  
  # A taxa_level that is not a rank name is treated as the feature level (OTU / ASV / Pfam)
  is_feature_level <- use_de || is.null(taxa_level) || !taxa_level %in% rank_all
  if (is_feature_level) {
    message("Using the feature level (no agglomeration)")
    phyloseq_counts <- phyloseq_obj
  } else {
    phyloseq_counts <- phyloseq_obj %>%
      tax_glom(taxrank = taxa_level)
  }
  
  # Groups to show
  if (is.null(group_var_order)) {
    group_var_order <- levels(droplevels(factor(data.frame(sample_data(phyloseq_counts))[[group_var]])))
  }
  
  # Keep only samples in the requested groups
  keep_samples <- data.frame(sample_data(phyloseq_counts))[[group_var]] %in% group_var_order
  phyloseq_counts <- prune_samples(keep_samples, phyloseq_counts)
  
  # Drop groups with too few samples to be meaningful
  grp_n <- as.vector(table(factor(data.frame(sample_data(phyloseq_counts))[[group_var]],
                                  levels = group_var_order)))
  group_var_order <- group_var_order[grp_n >= min_group_n]
  if (length(group_var_order) == 0) stop("No groups have at least min_group_n samples")
  if (use_maaslin && length(group_var_order) != 2) {
    stop("maaslin and de_res modes need exactly 2 groups in group_var_order")
  }
  phyloseq_counts <- prune_samples(
    data.frame(sample_data(phyloseq_counts))[[group_var]] %in% group_var_order, phyloseq_counts)
  
  # Second level of grouping (e.g. response beneath arm): samples are ordered by group_var, then sub_var,
  # and the columns are split hierarchically. The sub_var column is also added to the top annotation.
  use_sub <- !is.null(sub_var) && sub_var %in% colnames(data.frame(sample_data(phyloseq_counts)))
  if (use_sub && is.null(sub_levels)) {
    sub_levels <- levels(droplevels(factor(data.frame(sample_data(phyloseq_counts))[[sub_var]])))
  }
  
  # Top annotation data: the group_var column (plus sub_var when used)
  if (is.null(ha_column_df)) {
    ha_column_df <- data.frame(sample_data(phyloseq_counts), check.names = FALSE)[, c(group_var, if (use_sub) sub_var), drop = FALSE]
  } else if (all(sample_names(phyloseq_counts) %in% rownames(ha_column_df))) {
    ha_column_df <- ha_column_df[sample_names(phyloseq_counts), , drop = FALSE]
  }
  
  # Colors for the groups (Okabe-Ito fallback when group_var has no palette)
  okabe_ito <- c("#0072B2", "#D55E00", "#009E73", "#E69F00", "#56B4E9", "#CC79A7", "#F0E442", "#999999")
  if (is.null(group_color_pal_list)) group_color_pal_list <- list()
  if (is.null(group_color_pal_list[[group_var]])) {
    fallback_cols <- setNames(rep_len(okabe_ito, length(group_var_order)), group_var_order)
    if (group_var %in% colnames(ha_column_df)) group_color_pal_list[[group_var]] <- fallback_cols
    prev_cols <- fallback_cols
  } else {
    prev_cols <- group_color_pal_list[[group_var]]
    if (!is.null(names(prev_cols))) prev_cols <- prev_cols[group_var_order]
  }
  
  # transform to clr (DE mode keeps counts and transforms below)
  phyloseq_clr <- if (use_de) phyloseq_counts else microbiome::transform(phyloseq_counts, transform = "clr")
  
  # Get taxonomy
  df_tax <- data.frame(tax_table(phyloseq_clr), check.names = FALSE) %>%
    rownames_to_column(var = "tax_id")
  
  # Metadata
  df_meta <- data.frame(sample_data(phyloseq_clr))
  grp <- factor(df_meta[[group_var]], levels = group_var_order)
  
  # Matrices (taxa x samples)
  get_mat <- function(ps) {
    m <- as(otu_table(ps), "matrix")
    if (!taxa_are_rows(ps)) m <- t(m)
    m
  }
  clr_mat <- get_mat(phyloseq_clr)
  cnt_mat <- get_mat(phyloseq_counts)[rownames(clr_mat), colnames(clr_mat), drop = FALSE]
  
  # Order the columns by group_var, then sub_var; samples without a sub_var value form their own last group
  sub_grp <- NULL
  if (use_sub) {
    df_meta <- df_meta[colnames(clr_mat), , drop = FALSE]
    grp <- factor(df_meta[[group_var]], levels = group_var_order)
    sub_chr <- as.character(df_meta[[sub_var]])
    sub_chr[!sub_chr %in% sub_levels] <- "Unknown"
    sub_grp <- factor(sub_chr, levels = c(sub_levels, "Unknown"))
    sub_grp <- droplevels(sub_grp)
    ord <- order(grp, sub_grp)
    clr_mat <- clr_mat[, ord, drop = FALSE]
    cnt_mat <- cnt_mat[, ord, drop = FALSE]
    df_meta <- df_meta[ord, , drop = FALSE]
    grp <- grp[ord]
    sub_grp <- sub_grp[ord]
    if (all(colnames(clr_mat) %in% rownames(ha_column_df))) {
      ha_column_df <- ha_column_df[colnames(clr_mat), , drop = FALSE]
    }
    if (sub_var %in% colnames(ha_column_df)) {
      ha_column_df[[sub_var]] <- factor(ifelse(is.na(ha_column_df[[sub_var]]), NA, as.character(ha_column_df[[sub_var]])),
                                        levels = sub_levels)
    }
  }
  
  # DE mode values: detection (0/1), row z-score of log2 intensity, or row z-score of log2(CPM + 1)
  if (use_presence) {
    clr_mat <- (cnt_mat > 0) * 1
  } else if (use_de && value_type == "logintensity") {
    clr_mat <- t(scale(t(log2(clr_mat))))
    clr_mat[!is.finite(clr_mat)] <- 0
  } else if (use_de) {
    clr_mat <- sweep(clr_mat, 2, colSums(clr_mat), "/") * 1e6
    clr_mat <- t(scale(t(log2(clr_mat + 1))))
    clr_mat[!is.finite(clr_mat)] <- 0   # constant rows give NaN
  }
  
  # Overall prevalence (fraction of samples with non-zero abundance)
  prev_overall <- rowMeans(cnt_mat > 0)
  
  # Choose the taxa ----
  if (use_maaslin) {
    if (use_de) {
      df_for_heatmap <- de_res %>%
        mutate(eff = .data[[effect_col]]) %>%
        filter(.data[[de_cutoff_col]] <= de_cutoff, abs(eff) >= log2fc_cutoff,
               taxon %in% rownames(cnt_mat)) %>%
        arrange(pvalue) %>%
        transmute(feature = taxon, coef = eff, log2fc = eff,
                  pval = pvalue, padj = padj)
      
      take <- function(d, n) if (is.null(n) || is.na(n) || is.infinite(n)) d else head(d, n)
      
      if (!is.null(top_n_dir)) {
        # Separate caps per direction: first group (reference, negative effect), second group (positive effect)
        df_for_heatmap <- bind_rows(
          take(filter(df_for_heatmap, coef < 0), top_n_dir[1]),
          take(filter(df_for_heatmap, coef > 0), top_n_dir[2])
        ) %>% arrange(pval)
      } else if (!is.null(top_n)) {
        if (balance_dir) {
          by_dir <- df_for_heatmap %>%
            mutate(dir = sign(coef)) %>%
            group_by(dir) %>%
            slice_head(n = ceiling(top_n / 2)) %>%
            ungroup() %>%
            dplyr::select(-dir)
          fill <- df_for_heatmap %>%
            filter(!feature %in% by_dir$feature) %>%
            head(max(0, top_n - nrow(by_dir)))
          df_for_heatmap <- bind_rows(by_dir, fill) %>%
            arrange(pval) %>%
            head(top_n)
        } else {
          df_for_heatmap <- head(df_for_heatmap, top_n)   # already sorted by p value
        }
      }
      df_for_heatmap <- df_for_heatmap %>%
        mutate(qval = if (de_cutoff_col == "pvalue") pval else padj)
    } else {
      df_for_heatmap <- read_tsv(maaslin_output) %>%
        mutate(log2fc = log2(exp(coef))) %>%
        filter(`N.not.0` >= round(nrow(df_meta) * min_prev)) %>%
        mutate(feature = gsub("\\.", "|", feature)) %>%
        filter(qval <= qval_cutoff) %>%
        mutate(feature = gsub("X", "", feature)) %>%
        filter(abs(log2fc) >= log2fc_cutoff) %>%
        mutate(prev = prev_overall[feature])
      
      if (!is.null(top_n)) {
        df_for_heatmap <- df_for_heatmap %>% slice_max(prev, n = top_n, with_ties = FALSE)
      }
      df_for_heatmap <- df_for_heatmap %>% mutate(pval = NA_real_, padj = qval)
    }
    if (nrow(df_for_heatmap) == 0) stop("No features passed the filters")
    
    df_for_heatmap <- df_for_heatmap %>%
      mutate(qval = format.pval(qval, digits = 2)) %>%
      mutate(log2fc = round(log2fc, digits = 3)) %>%
      mutate(groupings = case_when(
        coef > 0 ~ paste0("High in ", group_var_order[2]),
        coef < 0 ~ paste0("High in ", group_var_order[1]),
      )) %>%
      dplyr::select(feature, coef, log2fc, qval, pval, padj, groupings)
    
    df_plot <- df_tax %>%
      filter(tax_id %in% df_for_heatmap$feature) %>%
      inner_join(df_for_heatmap, by = c("tax_id" = "feature")) %>%
      arrange(coef)
  } else {
    mean_abund <- rowMeans(sweep(cnt_mat, 2, colSums(cnt_mat), "/"))
    sel_ids <- switch(rank_by,
                      prevalence = names(sort(prev_overall, decreasing = TRUE)),
                      abundance  = names(sort(mean_abund, decreasing = TRUE)),
                      both       = rownames(cnt_mat)[order(-prev_overall, -mean_abund)]
    )
    if (!is.null(top_n)) sel_ids <- head(sel_ids, top_n)
    
    df_plot <- df_tax %>%
      filter(tax_id %in% sel_ids) %>%
      mutate(prev = prev_overall[tax_id]) %>%
      arrange(match(tax_id, sel_ids))
  }
  
  # Row labels
  if (!is.null(label_col)) {
    row_labels <- strip_prefix(df_plot[[label_col]])
    missing_label <- is.na(row_labels) | row_labels == "" | row_labels == "NO_NAME"
    row_labels[missing_label] <- df_plot$tax_id[missing_label]
  } else if (is_feature_level) {
    genus_col <- match_rank("genus")
    if (!is.na(genus_col)) {
      row_labels <- paste0(strip_prefix(df_plot[[genus_col]]), "_", df_plot$tax_id)
    } else {
      row_labels <- df_plot$tax_id
    }
  } else {
    row_labels <- strip_prefix(df_plot[[taxa_level]])
    missing_label <- is.na(row_labels) | row_labels == ""
    row_labels[missing_label] <- df_plot$tax_id[missing_label]
  }
  row_labels <- make.unique(row_labels)
  
  # Wrap long labels onto several lines
  if (!is.null(label_wrap)) {
    row_labels <- vapply(row_labels,
                         function(x) paste(strwrap(x, width = label_wrap), collapse = "\n"),
                         character(1), USE.NAMES = FALSE)
  }
  
  # Matrix for heatmap (raw clr, z-scored values, or detection in DE mode)
  mat_complex_heatmap <- clr_mat[df_plot$tax_id, , drop = FALSE]
  rownames(mat_complex_heatmap) <- row_labels
  
  # Column annotation
  ha_column <- HeatmapAnnotation(
    df = ha_column_df,
    col = group_color_pal_list[names(group_color_pal_list) %in% colnames(ha_column_df)],
    annotation_name_side = "left",
    na_col = "grey85",
    show_legend = !panel,
    show_annotation_name = !panel
  )
  
  # Prevalence by group (%) ----
  df_prev_plot <- sapply(group_var_order, function(g) {
    round(rowMeans(cnt_mat[df_plot$tax_id, grp == g, drop = FALSE] > 0) * 100, digits = 2)
  })
  df_prev_plot <- matrix(df_prev_plot, nrow = nrow(mat_complex_heatmap),
                         dimnames = list(row_labels, group_var_order))
  
  prev_anno <- anno_barplot(df_prev_plot,
                            which = "row",
                            beside = TRUE, attach = TRUE,
                            gp = gpar(fill = unname(prev_cols), col = "black", lwd = 0.3),
                            bar_width = 0.85,
                            width = unit(prev_w_mm, "mm")
  )
  
  # Left row annotation (higher taxonomic ranks) ----
  if (is.null(row_anno_ranks)) {
    anno_ranks <- character(0)
  } else {
    anno_ranks <- match_rank(row_anno_ranks)
    anno_ranks <- anno_ranks[!is.na(anno_ranks)]
  }
  
  if (length(anno_ranks) > 0) {
    df_row_anno <- as.data.frame(
      lapply(anno_ranks, function(r) strip_prefix(df_plot[[r]])),
      stringsAsFactors = FALSE
    )
    colnames(df_row_anno) <- anno_ranks
    row_ha <- rowAnnotation(df = df_row_anno, show_annotation_name = FALSE, show_legend = !panel)
  } else {
    row_ha <- NULL
  }
  
  # Right row annotation ----
  if (use_maaslin) {
    all_lv <- c(paste0("High in ", group_var_order[1]), paste0("High in ", group_var_order[2]))
    fac_row_split <- droplevels(factor(df_plot$groupings, levels = all_lv))
    
    # Effect size bars take the color of the group the taxon is higher in
    fc_cols <- ifelse(df_plot$coef > 0, unname(prev_cols)[2], unname(prev_cols)[1])
    fc_anno <- anno_barplot(df_plot$log2fc, which = "row", baseline = 0,
                            gp = gpar(fill = fc_cols, col = "black", lwd = 0.3),
                            bar_width = 0.85, width = unit(fc_w_mm, "mm"),
                            axis_param = list(gp = gpar(fontsize = 8)))
    fc_text <- anno_text(format(round(df_plot$log2fc, 2), nsmall = 2), which = "row",
                         gp = gpar(fontsize = 12))
    
    if (use_de && show_prev) {
      row_ha2 <- rowAnnotation(
        `P value` = anno_text(format.pval(df_plot$pval, digits = 2), gp = gpar(fontsize = 12)),
        `q value` = anno_text(format.pval(df_plot$padj, digits = 2), gp = gpar(fontsize = 12)),
        `Effect`  = fc_anno,
        `Value`   = fc_text,
        `Prevalence (%)` = prev_anno,
        annotation_label = c("P value", "q value", effect_label, "", "Prevalence (%)"),
        gap = unit(2, "mm"),
        annotation_name_side = "top",
        annotation_name_rot = 90,
        annotation_name_gp = gpar(fontsize = 12)
      )
    } else if (use_de) {
      row_ha2 <- rowAnnotation(
        `P value` = anno_text(format.pval(df_plot$pval, digits = 2), gp = gpar(fontsize = 12)),
        `q value` = anno_text(format.pval(df_plot$padj, digits = 2), gp = gpar(fontsize = 12)),
        `Effect`  = fc_anno,
        `Value`   = fc_text,
        annotation_label = c("P value", "q value", effect_label, ""),
        gap = unit(2, "mm"),
        annotation_name_side = "top",
        annotation_name_rot = 90,
        annotation_name_gp = gpar(fontsize = 12)
      )
    } else {
      row_ha2 <- rowAnnotation(
        `Adj. Pvalue` = anno_text(df_plot$qval, gp = gpar(fontsize = 12)),
        `Effect`  = fc_anno,
        `Value`   = fc_text,
        `Prevalence (%)` = prev_anno,
        annotation_label = c("Adj. Pvalue", effect_label, "", "Prevalence (%)"),
        gap = unit(2, "mm"),
        annotation_name_side = "top",
        annotation_name_rot = 90,
        annotation_name_gp = gpar(fontsize = 12)
      )
    }
    
    row_split_arg <- fac_row_split
    row_title_arg <- gt_render(
      levels(fac_row_split),
      r = unit(2, "pt"),
      padding = unit(c(-5, 4, 5, 2), "mm")
    )
  } else {
    row_ha2 <- rowAnnotation(
      `Prevalence (%)` = prev_anno,
      annotation_name_side = "top"
    )
    row_split_arg <- NULL
    row_title_arg <- NULL
  }
  
  # Heatmap render ----
  if (use_presence) {
    col_fun <- circlize::colorRamp2(c(0, 1), c("white", "#0072B2"))
    legend_param <- list(legend_direction = "horizontal", at = c(0, 1),
                         labels = c("Not detected", "Detected"),
                         legend_width = unit(4, "cm"),
                         annotation_legend_side = "bottom",
                         legend_gp = gpar(fontsize = 20))
    ht_name <- "Detection"
  } else {
    lim <- if (is.null(clr_lim)) quantile(mat_complex_heatmap, 0.98) else clr_lim
    lo  <- if (is.null(clr_lo)) min(0, quantile(mat_complex_heatmap, 0.02)) else clr_lo
    col_fun <- clr_col_fun(lim, lo)
    legend_param <- list(legend_direction = "horizontal",
                         legend_width = unit(6, "cm"),
                         annotation_legend_side = "bottom",
                         legend_gp = gpar(fontsize = 20))
    ht_name <- if (use_de && value_type == "logintensity") "Row z-score\nlog2 intensity" else
      if (use_de) "Row z-score\nlog2(CPM + 1)" else "Sample\nAbundances"
  }
  # Column slices: group_var, and sub_var nested inside it. Slices of the same group are close together,
  # different groups are further apart.
  if (use_sub) {
    col_split_arg <- data.frame(group = grp, sub = sub_grp)
    slice_key <- unique(data.frame(group = as.character(grp), sub = as.character(sub_grp)))
    slice_gaps_mm <- if (nrow(slice_key) > 1) {
      ifelse(slice_key$group[-nrow(slice_key)] == slice_key$group[-1], sub_gap_mm, gap_mm)
    } else numeric(0)
    col_gap_arg <- if (length(slice_gaps_mm) > 0) unit(slice_gaps_mm, "mm") else unit(gap_mm, "mm")
    col_title_arg <- NULL
    ht_width <- ncol(mat_complex_heatmap) * unit(cell_mm, "mm") + unit(sum(slice_gaps_mm), "mm")
  } else {
    col_split_arg <- grp
    col_gap_arg <- unit(gap_mm, "mm")
    col_title_arg <- NULL
    ht_width <- ncol(mat_complex_heatmap) * unit(cell_mm, "mm") +
      (length(group_var_order) - 1) * unit(gap_mm, "mm")
  }
  
  ht_map <- Heatmap(mat_complex_heatmap,
                    rect_gp = gpar(col = if (use_presence) "grey80" else "white", lwd = 0.2),
                    col = col_fun,
                    name = ht_name,
                    row_names_side = "left",
                    row_dend_side = "right",
                    top_annotation = ha_column,
                    cluster_columns = cluster_columns,
                    cluster_column_slices = FALSE,
                    column_split = col_split_arg,
                    column_gap = col_gap_arg,
                    column_title = col_title_arg,
                    column_title_rot = 90,
                    row_gap = unit(5, "mm"),
                    show_column_names = FALSE,
                    left_annotation = row_ha,
                    right_annotation = row_ha2,
                    row_split = row_split_arg,
                    row_title_side = "right",
                    row_title = row_title_arg,
                    cluster_rows = FALSE,
                    show_heatmap_legend = !panel,
                    heatmap_legend_param = legend_param,
                    width = ht_width,
                    height = nrow(mat_complex_heatmap) * unit(row_mm, "mm"),
                    row_names_gp = grid::gpar(fontsize = row_name_size, fontface = "italic")
  )
  
  return(ht_map)
}
# Draws one panel per group in group_var side by side, with top taxa chosen within each group.
# One shared color scale (2nd and 98th percentiles of clr pooled across panels), one shared group
# legend and one shared abundance legend. Saves a PNG sized to fit the panels.
# Requires: grid, ComplexHeatmap, circlize, create_heatmap(), clr_col_fun()
#
# @param ps phyloseq object, already filtered to the samples to plot
# @param file output png path
# @param title title drawn across the top of the plot. NULL for none
# @param row_name_size font size of the row labels
# @param height png height in inches. NULL sizes it from the number of rows and row_mm
# @param pad_mm extra width per panel for the prevalence bars and spacing. NULL uses prev_w_mm + 30
# @param min_group_n groups with fewer samples than this are dropped
# @param cell_mm width of each sample column in mm
# @param row_mm height of each taxon row in mm
# @param prev_w_mm width of the prevalence bar panel in mm
# @param ... passed to create_heatmap(), e.g. rank_by, row_anno_ranks

create_heatmap_panels <- function(ps, taxa_level, group_var, group_color_pal_list = NULL,
                                  top_n = 25, row_name_size = 14, file, title = NULL, height = NULL,
                                  pad_mm = NULL, min_group_n = 5, cell_mm = 8,
                                  row_mm = 8, prev_w_mm = 30, ...) {
  if (is.null(pad_mm)) pad_mm <- prev_w_mm + 30
  title_mm <- if (is.null(title)) 0 else 15
  grp_counts <- table(droplevels(factor(data.frame(sample_data(ps))[[group_var]])))
  groups <- names(grp_counts)[grp_counts >= min_group_n]
  if (length(groups) == 0) stop("No groups have at least min_group_n samples")
  
  pal <- group_color_pal_list[[group_var]]
  if (is.null(pal)) {
    pal <- setNames(rep_len(c("#0072B2", "#D55E00", "#009E73", "#E69F00", "#56B4E9", "#CC79A7"),
                            length(groups)), groups)
  }
  pal <- pal[groups]
  pal_list <- setNames(list(pal), group_var)
  
  build <- function(g, lim = NULL, lo = NULL) {
    ps_g <- prune_samples(data.frame(sample_data(ps))[[group_var]] %in% g, ps)
    create_heatmap(ps_g, taxa_level = taxa_level, group_var = group_var, group_var_order = g,
                   group_color_pal_list = pal_list, top_n = top_n, row_name_size = row_name_size,
                   clr_lim = lim, clr_lo = lo, panel = TRUE, min_group_n = min_group_n,
                   cell_mm = cell_mm, row_mm = row_mm, prev_w_mm = prev_w_mm, ...)
  }
  
  # Pass 1 gets the shared color limits, pass 2 rebuilds with them
  hts0 <- lapply(groups, build)
  pooled <- unlist(lapply(hts0, function(h) h@matrix))
  lim <- quantile(pooled, 0.98)
  lo  <- min(0, quantile(pooled, 0.02))
  hts <- lapply(groups, build, lim = lim, lo = lo)
  
  if (is.null(height)) {
    height <- (max(sapply(hts, function(h) nrow(h@matrix))) * row_mm + 110 + title_mm) / 25.4
  }
  
  # Panel widths: row label width + heatmap body + padding for the prevalence bars
  pdf(NULL)
  w_mm <- sapply(hts, function(h) {
    lab_w <- convertWidth(
      grobWidth(textGrob(rownames(h@matrix), gp = gpar(fontsize = row_name_size, fontface = "italic"))),
      "mm", valueOnly = TRUE)
    lab_w + cell_mm * ncol(h@matrix) + pad_mm
  })
  dev.off()
  
  lgd <- packLegend(
    Legend(title = group_var, labels = names(pal), legend_gp = gpar(fill = pal), nrow = 1,
           title_gp = gpar(fontsize = 14, fontface = "bold"), labels_gp = gpar(fontsize = 14)),
    Legend(title = "Sample\nAbundances", col_fun = clr_col_fun(lim, lo), direction = "horizontal",
           legend_width = unit(6, "cm"),
           title_gp = gpar(fontsize = 14, fontface = "bold"), labels_gp = gpar(fontsize = 14)),
    direction = "horizontal", max_width = unit(sum(w_mm), "mm")
  )
  
  png(file, width = sum(w_mm) / 25.4, height = height, units = "in", res = 200)
  grid.newpage()
  pushViewport(viewport(layout = grid.layout(3, length(hts), widths = unit(w_mm, "mm"),
                                             heights = unit.c(unit(title_mm, "mm"), unit(1, "null"), unit(40, "mm")))))
  if (!is.null(title)) {
    pushViewport(viewport(layout.pos.row = 1, layout.pos.col = 1:length(hts)))
    grid.text(title, x = unit(5, "mm"), just = "left", gp = gpar(fontsize = 24, fontface = "bold"))
    popViewport()
  }
  for (i in seq_along(hts)) {
    pushViewport(viewport(layout.pos.row = 2, layout.pos.col = i))
    draw(hts[[i]], newpage = FALSE)
    popViewport()
  }
  pushViewport(viewport(layout.pos.row = 3, layout.pos.col = 1:length(hts)))
  draw(lgd, x = unit(0.5, "npc"), y = unit(0.5, "npc"), just = "center")
  popViewport(2)
  dev.off()
}


## Shared helpers for the metabolomics heatmap scripts (global, ba, scfa) ----
# Requires: create_heatmap(), heatmap_width_in(), phyloseq, limma, ComplexHeatmap, grid, dplyr, tibble

tp_pal <- c("SCRN" = "#56B4E9", "RI" = "#E69F00", "MOI" = "#009E73", "EOI" = "#CC79A7")

make_title <- function(samples, model, selection) {
  paste0(samples, "\n", model, "; ", selection)
}

make_met_heatmap <- function(ps, res, file, title = NULL, group_var = "arm",
                             group_levels = c("Control", "High fiber"),
                             pal = get("arm_pal", envir = globalenv()),
                             sub_var = NULL, sub_levels = NULL, sub_pal = NULL,
                             row_name_size = 12, de_cutoff = 0.05, de_cutoff_col = "pvalue",
                             effect_cutoff = 0, top_n_dir = c(10, 10), label_wrap = 40, row_mm = 10) {
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  
  pal_list <- setNames(list(pal[group_levels]), group_var)
  if (!is.null(sub_var) && !is.null(sub_pal)) {
    pal_list[[sub_var]] <- sub_pal[names(sub_pal) %in% sub_levels]
  }
  
  ht <- tryCatch(
    create_heatmap(ps, group_var = group_var,
                   group_var_order = group_levels,
                   de_res = res, de_cutoff = de_cutoff, de_cutoff_col = de_cutoff_col,
                   effect_col = "log2FoldChange", effect_label = "Log2FC",
                   value_type = "logintensity", show_prev = FALSE,
                   log2fc_cutoff = effect_cutoff, top_n = NULL, top_n_dir = top_n_dir,
                   balance_dir = FALSE,
                   label_col = "metabolite",
                   label_wrap = label_wrap, row_mm = row_mm,
                   group_color_pal_list = pal_list,
                   sub_var = sub_var, sub_levels = sub_levels,
                   row_name_size = row_name_size, min_group_n = 3),
    error = function(e) { message("Skipping ", basename(file), ": ", conditionMessage(e)); NULL })
  if (is.null(ht)) return(invisible(NULL))
  message(basename(file), ": ", nrow(ht@matrix), " features")
  
  sz <- tryCatch(unlist(ComplexHeatmap::ht_size(ht, heatmap_legend_side = "bottom", merge_legend = TRUE)),
                 error = function(e) NULL)
  w_label <- heatmap_width_in(ht, row_name_size = row_name_size, n_groups = 2, pad_mm = 200)
  w_ht    <- if (!is.null(sz) && length(sz) >= 2) sz[[1]] / 25.4 + 1.5 else 0
  w <- max(w_label, w_ht) + 1.5
  if (!is.null(title)) {
    title_w <- max(nchar(strsplit(title, "\n")[[1]])) * 0.17 + 1
    w <- max(w, title_w)
  }
  h <- if (!is.null(sz) && length(sz) >= 2) sz[[2]] / 25.4 + 2.5 else (nrow(ht@matrix) * row_mm + 130) / 25.4
  # The title is drawn across the whole page above everything else (not over the heatmap body only), so a
  # long title on a narrow heatmap does not run into the P value / q value / Log2FC labels
  title_mm <- if (!is.null(title)) length(strsplit(title, "\n")[[1]]) * 9 + 6 else 0
  h <- h + title_mm / 25.4
  
  pdf(file, width = w, height = h + 0.8)
  draw(ht, heatmap_legend_side = "bottom", merge_legend = TRUE,
       padding = unit(c(5, 15, 25 + title_mm, 5), "mm"))   # bottom, left, top, right
  
  for (nm in c("P value", "q value")) {
    tryCatch(
      decorate_annotation(nm, {
        grid.text(nm, x = unit(0.5, "npc"), y = unit(1, "npc") + unit(2, "mm"),
                  rot = 90, just = "left", gp = gpar(fontsize = 12))
      }, slice = 1),
      error = function(e) message("Could not label '", nm, "': ", conditionMessage(e)))
  }
  if (!is.null(title)) {
    grid::upViewport(0)
    grid::grid.text(title, x = unit(0.5, "npc"), y = unit(1, "npc") - unit(3, "mm"), just = "top",
                    gp = gpar(fontsize = 20, fontface = "bold", lineheight = 1))
  }
  dev.off()
  invisible(ht)
}

# Two-group limma on a samples x metabolites log2 matrix ----
# lv = c(reference, comparison). paired = TRUE adds patient as a blocking factor and keeps only
# patients with a sample in both groups. Returns NULL if a group has fewer than min_n samples.
# The samples used are stored in attr(result, "ids").
da_two_group <- function(log_mat, raw_mat, meta, ids, var, lv, paired = FALSE,
                         trend = TRUE, min_n = 3) {
  ids <- intersect(ids, rownames(meta))
  grp <- factor(as.character(meta[ids, var]), levels = lv)
  ids <- ids[!is.na(grp)]
  grp <- grp[!is.na(grp)]
  pat <- as.character(meta[ids, "patient"])
  
  if (paired) {
    both <- intersect(pat[grp == lv[1]], pat[grp == lv[2]])
    use  <- pat %in% both
    ids <- ids[use]; grp <- grp[use]; pat <- pat[use]
    if (anyDuplicated(paste(pat, grp))) stop("More than one sample per patient and group")
  }
  
  n <- table(grp)
  if (any(n < min_n)) {
    message("Skipping ", lv[2], " vs ", lv[1], ": group sizes ", paste(n, collapse = " / "),
            " (need at least ", min_n, ")")
    return(NULL)
  }
  
  m <- t(log_mat[ids, , drop = FALSE])
  design <- if (paired) model.matrix(~ factor(pat) + grp) else model.matrix(~ grp)
  fit <- eBayes(lmFit(m, design), trend = trend, robust = TRUE)
  
  rm_ <- raw_mat[ids, colnames(log_mat), drop = FALSE]
  n_ref  <- colSums(!is.na(rm_[grp == lv[1], , drop = FALSE]))
  n_comp <- colSums(!is.na(rm_[grp == lv[2], , drop = FALSE]))
  
  res <- topTable(fit, coef = paste0("grp", lv[2]), number = Inf, sort.by = "none") %>%
    tibble::rownames_to_column("taxon") %>%
    dplyr::transmute(taxon, log2FoldChange = logFC, pvalue = P.Value, padj = adj.P.Val,
                     contrast = paste(lv[2], "vs", lv[1]),
                     n_obs_ref = n_ref[taxon], n_obs_comp = n_comp[taxon],
                     n_ref = as.integer(n[1]), n_comp = as.integer(n[2]))
  attr(res, "ids") <- ids
  res
}

# Runs every comparison and saves every heatmap for one dataset ----
# log_mat: samples x metabolites log2 matrix; raw_mat: same samples, intensities before imputation (NAs kept)
# phy: phyloseq of raw (imputed) intensities with all timepoints; meta: data.frame with rownames = sample IDs
# and columns arm, response, patient, timepoint_sub
# Columns in every heatmap are ordered by the comparison group (arm, or timepoint), then by response (sub_var)
run_met_heatmaps <- function(log_mat, raw_mat, phy, meta, fig_root, label, desc,
                             de_cutoff = 0.05, de_cutoff_col = "pvalue", top_n_dir = c(10, 10),
                             trend = TRUE, model_text = "log2, limma",
                             tp_levels = c("SCRN", "RI", "MOI", "EOI"),
                             arm_levels = c("Control", "High fiber"),
                             arm_colors = get("arm_pal", envir = globalenv()),
                             sub_var = "response", sub_levels = c("R", "NR"),
                             sub_colors = get("resp_pal", envir = globalenv())) {
  meta <- as.data.frame(meta)
  meta$patient <- as.character(meta$patient)
  meta$arm <- as.character(meta$arm)
  if (!is.null(sub_var) && sub_var %in% names(meta)) meta[[sub_var]] <- as.character(meta[[sub_var]])
  dir.create(fig_root, recursive = TRUE, showWarnings = FALSE)
  
  cut_txt <- if (de_cutoff_col == "padj") "q" else "nominal p"
  sel_text <- if (de_cutoff >= 1) {
    paste0("all ", ncol(log_mat), " ", desc, " shown regardless of significance")
  } else if (all(is.infinite(top_n_dir))) {
    paste0("all ", desc, " with ", cut_txt, " < ", de_cutoff)
  } else {
    paste0("top ", top_n_dir[1], " ", desc, " per direction with ", cut_txt, " < ", de_cutoff)
  }
  
  out <- list()
  
  run_one <- function(ids, var, lv, paired, pal, file, title_samples, model, comparison) {
    res <- da_two_group(log_mat, raw_mat, meta, ids, var, lv, paired = paired, trend = trend)
    if (is.null(res)) return(invisible(NULL))
    used <- attr(res, "ids")
    cat(comparison, ": n =", res$n_ref[1], "vs", res$n_comp[1], "| nominal p < 0.05:",
        sum(res$pvalue < 0.05), "| q < 0.05:", sum(res$padj < 0.05), "\n")
    make_met_heatmap(prune_samples(used, phy), res, file, group_var = var, group_levels = lv,
                     pal = pal, sub_var = sub_var, sub_levels = sub_levels, sub_pal = sub_colors,
                     de_cutoff = de_cutoff, de_cutoff_col = de_cutoff_col,
                     top_n_dir = top_n_dir,
                     title = make_title(title_samples, model, sel_text))
    out[[comparison]] <<- dplyr::mutate(as.data.frame(res), comparison = comparison)
  }
  
  # 1. Arm comparison at each timepoint ----
  for (tp in tp_levels) {
    ids <- rownames(meta)[which(meta$timepoint_sub == tp)]
    run_one(ids, "arm", arm_levels, FALSE, arm_colors,
            file.path(fig_root, "arm", paste0("heatmap_", label, "_arm_", tp, ".pdf")),
            paste0("Differential abundance of ", desc, " at ", tp),
            paste0(model_text, "; ", arm_levels[2], " vs ", arm_levels[1]),
            paste0("arm_", tp))
  }
  
  # 2. Paired timepoint comparisons within each arm ----
  pairs <- utils::combn(tp_levels, 2, simplify = FALSE)   # earlier timepoint is the reference
  for (a in arm_levels) {
    a_dir <- gsub(" ", "_", a)
    for (p in pairs) {
      ids <- rownames(meta)[which(meta$arm == a & meta$timepoint_sub %in% p)]
      run_one(ids, "timepoint_sub", p, TRUE, tp_pal,
              file.path(fig_root, "timepoint", a_dir,
                        paste0("heatmap_", label, "_", a_dir, "_", p[2], "_vs_", p[1], ".pdf")),
              paste0("Differential abundance of ", desc, " in ", a, " arm: ", p[2], " vs ", p[1]),
              paste0(model_text, ", paired by patient"),
              paste0(a_dir, "_", p[2], "_vs_", p[1]))
    }
  }
  
  all_res <- dplyr::bind_rows(out)
  utils::write.csv(all_res, file.path(fig_root, paste0("results_", label, "_all_comparisons.csv")),
                   row.names = FALSE)
  invisible(all_res)
}







# Runs every comparison with response as the effect (arm is ignored) and saves every heatmap for one dataset ----
# Same inputs as run_met_heatmaps. Samples without a response (NA) are left out.
# Heatmap columns are grouped by the comparison group (response, or timepoint), then by arm (sub_var), with an arm annotation.
# The arm comparison itself is not run here; arm is only displayed.
run_met_heatmaps_response <- function(log_mat, raw_mat, phy, meta, fig_root, label, desc,
                                      de_cutoff = 0.05, de_cutoff_col = "pvalue", top_n_dir = c(10, 10),
                                      trend = TRUE, model_text = "log2, limma",
                                      tp_levels = c("SCRN", "RI", "MOI", "EOI"),
                                      resp_levels = c("NR", "R"),   # first is the reference, so positive = higher in R
                                      resp_colors = get("resp_pal", envir = globalenv()),
                                      sub_var = "arm", sub_levels = c("Control", "High fiber"),
                                      sub_colors = get("arm_pal", envir = globalenv())) {
  meta <- as.data.frame(meta)
  if (!is.null(sub_var) && sub_var %in% names(meta)) meta[[sub_var]] <- as.character(meta[[sub_var]])
  meta$patient <- as.character(meta$patient)
  meta$response <- as.character(meta$response)
  dir.create(fig_root, recursive = TRUE, showWarnings = FALSE)
  
  cut_txt <- if (de_cutoff_col == "padj") "q" else "nominal p"
  sel_text <- if (de_cutoff >= 1) {
    paste0("all ", ncol(log_mat), " ", desc, " shown regardless of significance")
  } else if (all(is.infinite(top_n_dir))) {
    paste0("all ", desc, " with ", cut_txt, " < ", de_cutoff)
  } else {
    paste0("top ", top_n_dir[1], " ", desc, " per direction with ", cut_txt, " < ", de_cutoff)
  }
  
  out <- list()
  
  run_one <- function(ids, var, lv, paired, pal, file, title_samples, model, comparison) {
    res <- da_two_group(log_mat, raw_mat, meta, ids, var, lv, paired = paired, trend = trend)
    if (is.null(res)) return(invisible(NULL))
    used <- attr(res, "ids")
    cat(comparison, ": n =", res$n_ref[1], "vs", res$n_comp[1], "| nominal p < 0.05:",
        sum(res$pvalue < 0.05), "| q < 0.05:", sum(res$padj < 0.05), "\n")
    make_met_heatmap(prune_samples(used, phy), res, file, group_var = var, group_levels = lv,
                     pal = pal, sub_var = sub_var, sub_levels = sub_levels, sub_pal = sub_colors,
                     de_cutoff = de_cutoff, de_cutoff_col = de_cutoff_col,
                     top_n_dir = top_n_dir,
                     title = make_title(title_samples, model, sel_text))
    out[[comparison]] <<- dplyr::mutate(as.data.frame(res), comparison = comparison)
  }
  
  # 1. Response comparison at each timepoint ----
  for (tp in tp_levels) {
    ids <- rownames(meta)[which(meta$timepoint_sub == tp & meta$response %in% resp_levels)]
    run_one(ids, "response", resp_levels, FALSE, resp_colors,
            file.path(fig_root, "response", paste0("heatmap_", label, "_response_", tp, ".pdf")),
            paste0("Differential abundance of ", desc, " at ", tp),
            paste0(model_text, "; ", resp_levels[2], " vs ", resp_levels[1]),
            paste0("response_", tp))
  }
  
  # 2. Paired timepoint comparisons within each response group ----
  pairs <- utils::combn(tp_levels, 2, simplify = FALSE)   # earlier timepoint is the reference
  for (r in resp_levels) {
    for (p in pairs) {
      ids <- rownames(meta)[which(meta$response == r & meta$timepoint_sub %in% p)]
      run_one(ids, "timepoint_sub", p, TRUE, tp_pal,
              file.path(fig_root, "timepoint", r,
                        paste0("heatmap_", label, "_", r, "_", p[2], "_vs_", p[1], ".pdf")),
              paste0("Differential abundance of ", desc, " in ", r, " response group: ", p[2], " vs ", p[1]),
              paste0(model_text, ", paired by patient"),
              paste0(r, "_", p[2], "_vs_", p[1]))
    }
  }
  
  all_res <- dplyr::bind_rows(out)
  utils::write.csv(all_res, file.path(fig_root, paste0("results_", label, "_response_all_comparisons.csv")),
                   row.names = FALSE)
  invisible(all_res)
}
