# ┌────────────────────────────────────────────────────────────────────────────────┐
# │ Commonly used functions                                                        │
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
# │ Volcano plot                                                                   │
# └────────────────────────────────────────────────────────────────────────────────┘

add_volcano <- function(df, theme_size) {
  # Create the Color column
  df$Color <- "Not Significant"
  df$Color[df$`Pr(>|t|)` < 0.05 & df$Estimate > 0.58] <- "Up-regulated"
  df$Color[df$`Pr(>|t|)` < 0.05 & df$Estimate < -0.58] <- "Down-regulated"
  df$Color <- factor(df$Color, levels = c("Not Significant", "Up-regulated", "Down-regulated"))

  plt <- ggplot(df, aes(
    x = Estimate, y = -log10(`Pr(>|t|)`),
    fill = Color, shape = Color, label = Gene
  )) +
    geom_hline(yintercept = -log10(0.05), lty = "dashed") +
     geom_point(size = 2, color = "black", alpha = 0.5) +
    labs(
      y = expression("-log"[10] * "(p-value)"),
      fill = "", shape = ""
    ) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
    theme_classic(base_size = theme_size) +
    theme(legend.position = "none")

  return(plt)
}

# ┌────────────────────────────────────────────────────────────────────────────────┐
# │ Plotting style                                                                 │
# └────────────────────────────────────────────────────────────────────────────────┘

line_width <- 0.5 / 2.134

theme_publication <- theme_classic(
  base_family = "Helvetica",
  base_size = 7,
  base_line_size = line_width,
  base_rect_size = line_width
) +
  theme(

    # Plot
    plot.margin = margin(1, 1, 1, 1),
    plot.background = element_blank(),
    panel.border = element_rect(color = "black", fill = NA),

    # Axes
    axis.line = element_blank(),
    axis.ticks = element_line(color = "black"),
    axis.text = element_text(color = "black", size = 7),

    # Legend
    legend.background = element_blank(),
    legend.margin = margin(0, 0, 0, 0),
    legend.box.spacing = unit(2, "pt"),
    legend.key.size = unit(6, "pt"),
    legend.spacing.y = unit(1, "pt"),
    legend.text = element_text(size = 7),

    # Facets
    strip.text = element_text(size = 7, color = "black"),
    strip.background = element_rect(
      fill = "grey94", color = "black", linewidth = line_width
    )
  )

