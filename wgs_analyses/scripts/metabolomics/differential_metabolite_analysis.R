library(readxl)
library(limma)
library(dplyr)
library(tibble)
library(writexl)

# Functions ----
# limma comparison of two groups (lv[2] vs lv[1], lv[1] is the reference) on a samples x metabolites
# log2 matrix. paired = TRUE adds patient as a blocking factor and keeps only patients with a sample
# in both groups. Returns NULL if a group has fewer than min_n samples.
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

# Settings ----
meta_cols    <- c("sample_id", "patient", "arm", "response", "timepoint", "week", "timepoint_sub")
tp_levels    <- c("SCRN", "RI", "MOI", "EOI")
arm_levels   <- c("Control", "High fiber")
min_obs_frac <- 0.5            # keep metabolites observed in at least this fraction of samples
trend        <- TRUE
table_root   <- "output/tables/metabolomics/global"
dir.create(table_root, recursive = TRUE, showWarnings = FALSE)

# Runs one comparison and returns its results with a comparison column, or NULL if skipped ----
run_comparison <- function(log_mat, raw_mat, meta, ids, var, lv, paired, comparison) {
  res <- da_two_group(log_mat, raw_mat, meta, ids, var, lv, paired = paired, trend = trend)
  if (is.null(res)) return(NULL)
  cat(comparison, ": n =", res$n_ref[1], "vs", res$n_comp[1], "| nominal p < 0.05:",
      sum(res$pvalue < 0.05), "| q < 0.05:", sum(res$padj < 0.05), "\n")
  dplyr::mutate(as.data.frame(res), comparison = comparison)
}

# Both matrices, with the unlabelled metabolites (names starting with "X-") removed ----
for (matrix_type in c("serum", "stool")) {
  
  # Load data ----
  # Compiled by compile_metabolomics_data.R. Samples are already selected (SCRN, RI, MOI, EOI),
  # one per patient per timepoint_sub. The stool Metabolon file is median-scaled with the vendor's
  # minimum imputation already applied, so the half-minimum step does nothing there.
  met_df <- read_excel(file.path("data",
                                 paste0(matrix_type, "_metabolomics_data.xlsx")),
                       sheet = "global")
  met_markers <- setdiff(names(met_df), meta_cols)
  
  # Sample metadata, keyed on sample_id ----
  md_met <- met_df %>%
    dplyr::select(sample_id, patient, arm, timepoint_sub) %>%
    dplyr::mutate(patient = as.character(patient),
                  arm = as.character(arm)) %>%
    tibble::column_to_rownames("sample_id")
  
  cat("\n##########", matrix_type, "##########\n")
  print(table(md_met$timepoint_sub, md_met$arm))
  print(sapply(tp_levels,
               function(tp) any(duplicated(md_met$patient[md_met$timepoint_sub == tp]))))   # all should be FALSE
  
  markers_use <- met_markers[!grepl("^X-", met_markers)]
  cat("metabolites entering the analysis:", length(markers_use), "of", length(met_markers), "\n")
  
  # Intensities, with half-minimum imputation as a safeguard ----
  raw_mat <- met_df %>%
    dplyr::select(dplyr::all_of(markers_use)) %>%
    as.matrix()
  storage.mode(raw_mat) <- "numeric"
  rownames(raw_mat) <- met_df$sample_id
  
  # Non-positive values are treated as missing
  raw_mat[!is.na(raw_mat) & raw_mat <= 0] <- NA
  cat("NA or non-positive cells:", sum(is.na(raw_mat)), "\n")
  
  frac_obs <- colMeans(!is.na(raw_mat))
  raw_mat  <- raw_mat[, frac_obs > 0 & frac_obs >= min_obs_frac, drop = FALSE]
  
  half_min <- apply(raw_mat, 2, min, na.rm = TRUE) / 2
  imp_mat  <- raw_mat
  for (j in seq_len(ncol(imp_mat))) imp_mat[is.na(imp_mat[, j]), j] <- half_min[j]
  
  imp_mat <- imp_mat[, apply(imp_mat, 2, sd) > 0, drop = FALSE]
  imp_log <- log2(imp_mat)
  cat("metabolites kept:", ncol(imp_log), "of", length(met_markers), "\n")
  
  # Tie check: many samples at a metabolite's minimum suggests vendor imputation ----
  at_min <- apply(imp_mat, 2, function(x) sum(x == min(x)))
  tie_frac <- at_min / nrow(imp_mat)
  cat("metabolites with > 50% of samples at the minimum:", sum(tie_frac > 0.5), "\n")
  
  pairs <- utils::combn(tp_levels, 2, simplify = FALSE)   # earlier timepoint is the reference
  res_list <- list()
  
  # Effect of arm ----
  # 1. High fiber vs Control at each timepoint
  for (tp in tp_levels) {
    ids <- rownames(md_met)[which(md_met$timepoint_sub == tp)]
    cmp <- paste0("arm_", tp)
    res_list[[cmp]] <- run_comparison(imp_log, raw_mat, md_met, ids, "arm", arm_levels, FALSE, cmp)
  }
  # 2. Paired timepoint comparisons within each arm
  for (a in arm_levels) {
    a_dir <- gsub(" ", "_", a)
    for (p in pairs) {
      ids <- rownames(md_met)[which(md_met$arm == a & md_met$timepoint_sub %in% p)]
      cmp <- paste0(a_dir, "_", p[2], "_vs_", p[1])
      res_list[[cmp]] <- run_comparison(imp_log, raw_mat, md_met, ids, "timepoint_sub", p, TRUE, cmp)
    }
  }
  
  # Combine and write ----
  all_res <- dplyr::bind_rows(res_list)
  out_file <- file.path(table_root, paste0("results_", matrix_type, "_metab_all_comparisons.xlsx"))
  writexl::write_xlsx(all_res, out_file)
  cat("written:", out_file, "\n")
}
