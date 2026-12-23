# ┌────────────────────────────────────────────────────────────────────────────────┐
# │ Common functions                                                               │
# └────────────────────────────────────────────────────────────────────────────────┘

# ┌────────────────────────────────────────────────────────────────────────────────┐
# │ Session info                                                                   │
# └────────────────────────────────────────────────────────────────────────────────┘

# Extract essential session details for debugging and reproducibility

# Combine both attached packages and those loaded only
all_pkgs <- c(sessionInfo()$otherPkgs, sessionInfo()$loadedOnly)

# Create a data frame with package names and their version numbers
all_loaded_packages <- data.frame(
  Package = names(all_pkgs),
  Version = sapply(all_pkgs, function(pkg) pkg$Version),
  stringsAsFactors = FALSE
)

# Create a list containing the R version, platform, and all loaded packages info
essential_info <- list(
  R.version = R.version.string,
  Platform = R.version$platform,
  All.loaded.packages = all_loaded_packages
)

# Save the essential info to a text file
sink("session_info.txt")
print(essential_info)
sink()

# ┌────────────────────────────────────────────────────────────────────────────────┐
# │ mixedModelDE: Modified from GeoMxTools:mixedModelDE() by Bruker                │
# │ https://github.com/Nanostring-Biostats/GeomxTools/blob/master/R/.              │
# │ NanoStringGeoMxSet-de.R                                                        │
# │ * per gene diagnostics added                                                  │
# └────────────────────────────────────────────────────────────────────────────────┘

mixedModelDE_diag <- function(object, elt = "exprs", modelFormula = NULL,
                              groupVar = "group", pAdjust = "BY", pairwise = TRUE,
                              singularTol = 1e-4) {
    if (is.null(modelFormula)) modelFormula <- design(object)
    mTerms <- all.vars(modelFormula)
    mTerms <- mTerms[mTerms != "1"]
    if (!groupVar %in% mTerms) stop("groupVar needs to be defined as fixed effect in the model.")
    if (any(!mTerms %in% names(sData(object)))) stop("Not all terms in the model formula are in pheno or protocol data.")

    pDat <- sData(object)[, mTerms, drop = FALSE]
    for (i in names(pDat)) {
        if (is.character(pDat[[i]])) pDat[[i]] <- as.factor(pDat[[i]])
    }

    deFunc <- function(expr, groupVar, pDat, modelFormula, pairwise = TRUE) {
        dat <- data.frame(expr = expr, pDat)

        # Capture convergence warnings
        convWarn <- FALSE
        lmOut <- withCallingHandlers(
            suppressMessages(lmerTest::lmer(modelFormula, dat)),
            warning = function(w) {
                convWarn <<- TRUE
                invokeRestart("muffleWarning")
            }
        )

        # Singular fit check
        sing <- lme4::isSingular(lmOut, tol = singularTol)

        # Extract variance of random effect
        pvar <- if (nrow(as.data.frame(lme4::VarCorr(lmOut))) > 0) {
            as.data.frame(lme4::VarCorr(lmOut))$vcov[1]
        } else {
            NA_real_
        }
        # Degrees of freedom for the first fixed effect term (groupVar)
        co <- summary(lmOut)$coefficients
        trm <- grep(groupVar, rownames(co), value = TRUE)[1]
        ddf <- if (!is.na(trm) && length(trm) > 0 && trm %in% rownames(co)) {
            co[trm, "df"]
        } else {
            NA_real_
        }

        lsm <- lmerTest::ls_means(lmOut, which = groupVar, pairwise = pairwise)
        anovaOut <- matrix(
            stats::anova(lmOut)[groupVar, "Pr(>F)"],
            ncol = 1,
            dimnames = list(groupVar, "Pr(>F)")
        )
        lsmOut <- matrix(
            cbind(lsm[, "Estimate"], lsm[, "Pr(>|t|)"]),
            ncol = 2,
            dimnames = list(
                gsub(groupVar, "", rownames(lsm)),
                c("Estimate", "Pr(>|t|)")
            )
        )
        # Diagnostics: singular fit, convergence warning, patient variance, degrees of freedom
        diagOut <- matrix(
            c(sing, !convWarn, pvar, ddf),
            ncol = 4,
            dimnames = list("diag", c("singular", "converged", "patient_var", "df"))
        )

        list(anova = anovaOut, lsmeans = lsmOut, diag = diagOut)
    }

    form <- stats::formula(paste("expr", as.character(modelFormula)[2], sep = " ~ "))
    mixedOut <- assayDataApply(object, 1, deFunc, groupVar, pDat, form, pairwise, elt = elt)

    if (!is.null(pAdjust)) {
        mixedOut["anova", ] <- stats::p.adjust(mixedOut["anova", ], method = pAdjust)
    }

    mixedOut
}

# ┌────────────────────────────────────────────────────────────────────────────────┐
# │ Plotting function                                                              │
# └────────────────────────────────────────────────────────────────────────────────┘

line_width <- 0.5 / 2.134

theme_publication <- theme_classic(
  base_family = "Helvetica",
  base_size = 7,
  base_line_size = line_width,
  base_rect_size = line_width
) +
  theme(
    plot.margin = margin(1, 1, 1, 1),
    plot.background = element_blank(),
    panel.border = element_rect(color = "black", fill = NA),
    axis.line = element_blank(),
    axis.ticks = element_line(color = "black"),
    axis.text = element_text(color = "black", size = 7),
    legend.background = element_blank(),
    legend.margin = margin(0, 0, 0, 0),
    legend.box.spacing = unit(2, "pt"),
    legend.key.size = unit(6, "pt"),
    legend.spacing.y = unit(1, "pt"),
    legend.text = element_text(size = 7),
    strip.text = element_text(size = 7, color = "black"),
    strip.background = element_rect(
      fill = "grey94", color = "black", linewidth = line_width
    )
  )

# ┌────────────────────────────────────────────────────────────────────────────────┐
# │ Metabolomics heatmap function                                                  │
# └────────────────────────────────────────────────────────────────────────────────┘

make_heatmap <- function(data, selected, labels, sample_type) {

  serum <- sample_type == "serum"

  ht_opt(DIMNAME_PADDING = unit(0.4, "mm"))

  # Settings
  delta <- expression(paste("(", symbol("D"), " from SC)"))

  figure_panels <- tibble(
    gp = c("arm", "High_fiber", "Control"),
    title = c("High fiber", "High fiber", "Control"),
    subtitle = list(paste0("vs Control (", sample_type, ")"), delta, delta),
    limit = if (serum) c(2.5, 1.5, 3.5) else c(3.5, 4.5, 4), # based on max(abs(log2FC))
    palette = list(
      c("#A3BF4B", "#D6E49C", "white", "#86B97E", "#275B2E"),
      c("#6E6E6E", "#BDBDBD", "white", "#86B97E", "#275B2E"),
      c("#6E6E6E", "#BDBDBD", "white", "#D1DFA5", "#A3BF4B")
    )
  ) %>%
    mutate(col_fun = map2(limit, palette, ~ colorRamp2(seq(-.x, .x, length.out = 5), .y)))

  # Build figure panels
  build_panel <- function(gp, col_fun) {

    timepoints <- c("RI", "MOI", "EOI")
    if (gp == "arm") timepoints <- c("SC", timepoints)

    df <- data %>%
      filter(group == gp) %>%
      mutate(
        metabolite = factor(metabolite, selected$metabolite),
        timepoint = factor(timepoint, timepoints)
      )

    mat <- function(x) tapply(x, list(df$metabolite, df$timepoint), c)

    log2fc <- mat(df$log2FoldChange)
    pval <- mat(df$pvalue)

    Heatmap(
      log2fc,
      name = gp,
      col = col_fun,
      na_col = "#E8E8E8",
      rect_gp = gpar(col = "grey80", lwd = 0.2),
      width = unit(3.525 * length(timepoints), "mm"),
      height = unit(26.16, "mm"),
      cluster_rows = FALSE,
      row_split = factor(selected$diet, c("High_fiber", "Control")),
      row_title = NULL,
      row_gap = unit(1.2, "mm"),
      show_row_names = gp == "Control",
      row_labels = labels,
      row_names_gp = gpar(fontsize = 5),
      cluster_columns = FALSE,
      column_names_gp = gpar(fontsize = 5),
      show_heatmap_legend = FALSE,
      cell_fun = function(j, i, x, y, w, h, fill) {
        if (isTRUE(pval[i, j] < 0.05))
          grid.points(x, y, pch = 16, size = unit(1.09, "mm"),
                      gp = gpar(col = "grey10"))
      }
    )
  }

  # Combine heatmaps
  heatmaps <- map2(figure_panels$gp, figure_panels$col_fun, build_panel) %>%
    purrr::reduce(`+`)

  # Text formatting
  txt <- function(label, x, y, just = c("centre", "top")) {
    grid.text(label, x, y, just = just, gp = gpar(fontsize = 5))
  }

  # Add titles and color bars
  decorate_panel <- function(gp, title, subtitle, limit, col_fun, ...) {

    # Titles
    decorate_heatmap_body(gp, row_slice = 1, {
      txt(title, 0.5, unit(1, "npc") + unit(2.92, "mm"), c("centre", "bottom"))
      txt(subtitle, 0.5, unit(1, "npc") + unit(0.8, "mm"), c("centre", "bottom"))
    })

    # Color bars
    decorate_heatmap_body(gp, row_slice = if (serum) 2 else 1, {
      grid.rect(
        (1:101 - 0.5) / 101, unit(-4.53, "mm"),
        1.05 / 101, unit(1.4, "mm"),
        just = c("centre", "top"),
        gp = gpar(fill = col_fun(seq(-limit, limit, length.out = 101)), col = NA)
      )

      txt(parse(text = sprintf('paste(symbol("-"), "%s")', limit)), 0, unit(-6.28, "mm"))
      txt("0", 0.5, unit(-6.28, "mm"))
      txt(limit, 1, unit(-6.28, "mm"))

      if (gp == "Control")
        txt("log2FC", unit(1, "npc") + unit(if (serum) 2.34 else 1.6, "mm"),
            unit(-5.23, "mm"), "left")
    })
  }

  # Export PDF
  filename <- paste0(str_to_title(sample_type), "_metabolomics_heatmap_combined.pdf")

  pdf(
    here::here("Output", "Figures", "Metabolomics", filename),
    width = (if (serum) 73 else 81) / 25.4,
    height = (if (serum) 43 else 41) / 25.4,
    useDingbats = FALSE, encoding = "WinAnsi"
  )

  on.exit(dev.off())

  draw(
    heatmaps,
    ht_gap = unit(4.28, "mm"),
    padding = unit(c(4.79, 1.84, 5.33, 0.1), "mm")
  )

  pwalk(figure_panels, decorate_panel)
}
