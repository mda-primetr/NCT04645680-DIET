library(readxl)
library(dplyr)
library(tibble)
library(ggplot2)
library(ggpubr)
library(vegan)
library(permute)

# Load data ----


stool_selected_samples <- read_excel(
  "data/stool_metabolomics_data.xlsx",
  sheet = "global"
) %>%
  filter(!is.na(timepoint_sub))

meta_cols <- c("sample_id", "patient", "arm", "response", "timepoint", "week", "timepoint_sub")
stool_markers <- setdiff(names(stool_selected_samples), meta_cols)

# Define color palette ----

arm_pal <- c("Control" = '#a3c14a',
             "High fiber" = '#2c5e2e')

# Build log2 marker matrix (drop markers with NA, non-positive, or constant values) ----

stool_metab_mat <- stool_selected_samples %>%
  dplyr::select(dplyr::all_of(stool_markers)) %>%
  as.matrix()

rownames(stool_metab_mat) <- stool_selected_samples$sample_id

stool_keep <- apply(stool_metab_mat, 2, function(x) all(!is.na(x) & x > 0) && sd(x) > 0)

stool_metab_mat <- log2(stool_metab_mat[, stool_keep])

# PCoA ----

stool_metab_dist <- dist(scale(stool_metab_mat), method = "euclidean")

stool_metab_pcoa <- cmdscale(stool_metab_dist, k = 2, eig = TRUE)

stool_pct_var <- 100 * stool_metab_pcoa$eig[1:2] / sum(stool_metab_pcoa$eig[stool_metab_pcoa$eig > 0])

stool_pcoa_df_traj <- stool_metab_pcoa$points %>%
  as.data.frame() %>%
  setNames(c("axis_1", "axis_2")) %>%
  tibble::rownames_to_column("sample_id") %>%
  dplyr::left_join(dplyr::select(stool_selected_samples, sample_id, patient, arm, timepoint_sub),
                   by = "sample_id") %>%
  dplyr::mutate(timepoint_sub = factor(timepoint_sub,
                                       levels = c("SCRN", "RI", "MOI", "EOI"))) %>%
  dplyr::arrange(patient, timepoint_sub)

# PCoA plot: SCRN -> RI -> MOI -> EOI trajectory per patient, faceted by arm ----

stool_timepoint_sub_shapes <- c("SCRN" = 16, "RI" = 17, "MOI" = 18, "EOI" = 15)

stool_pcoa_traj_plot <- stool_pcoa_df_traj %>%
  ggplot(aes(x = axis_1, y = axis_2)) +
  geom_path(aes(group = patient, color = arm),
            arrow = arrow(length = unit(0.25, "cm"), type = "closed"),
            alpha = 0.4,
            linewidth = 0.4) +
  geom_point(aes(shape = timepoint_sub, color = arm), size = 1.5) +
  facet_wrap(~ arm) +
  scale_color_manual(values = arm_pal) +
  scale_shape_manual(values = stool_timepoint_sub_shapes) +
  theme_classic() +
  labs(x = paste0("PCoA Axis 1 (", formatC(stool_pct_var[1], digits = 2, format = "f"), "%)"),
       y = paste0("PCoA Axis 2 (", formatC(stool_pct_var[2], digits = 2, format = "f"), "%)"),
       shape = "Timepoint",
       color = "Arm") +
  ggtitle("Stool global metabolomics")

stool_pcoa_traj_plot

# PERMANOVA: timepoint_sub * arm ----

stool_permanova_meta <- stool_selected_samples %>%
  dplyr::slice(match(labels(stool_metab_dist), sample_id)) %>%
  dplyr::select(sample_id, patient, arm, timepoint_sub) %>%
  dplyr::mutate(timepoint_sub = factor(timepoint_sub, levels = c("SCRN", "RI", "MOI", "EOI")),
                arm = factor(arm),
                patient = factor(patient))

## Within-patient permutation (valid for timepoint_sub) ----

set.seed(123)

stool_adonis_res <- vegan::adonis2(stool_metab_dist ~ timepoint_sub * arm,
                                   data = stool_permanova_meta,
                                   permutations = permute::how(blocks = stool_permanova_meta$patient,
                                                               nperm = 999),
                                   by = "terms")

stool_adonis_df <- stool_adonis_res %>%
  data.frame() %>%
  dplyr::mutate(dplyr::across(-Df, \(x) round(x, digits = 3)))

## Whole-patient permutation (valid for arm and timepoint_sub:arm) ----

stool_patient_arm <- stool_permanova_meta %>%
  dplyr::distinct(patient, arm)

stool_term_F <- function(meta) {
  res <- vegan::adonis2(stool_metab_dist ~ timepoint_sub * arm,
                        data = meta,
                        by = "terms",
                        permutations = 2)
  res$F[rownames(res) %in% c("arm", "timepoint_sub:arm")]
}

stool_obs_F <- stool_term_F(stool_permanova_meta)

set.seed(123)

n_perm <- 999

stool_perm_F <- replicate(n_perm, {
  shuffled <- stool_patient_arm %>%
    dplyr::mutate(arm = sample(arm))
  meta_perm <- stool_permanova_meta %>%
    dplyr::mutate(arm = shuffled$arm[match(patient, shuffled$patient)])
  stool_term_F(meta_perm)
})

stool_perm_p <- (rowSums(stool_perm_F >= stool_obs_F) + 1) / (n_perm + 1)

stool_adonis_df["arm", "Pr..F."] <- round(stool_perm_p[1], 3)
stool_adonis_df["timepoint_sub:arm", "Pr..F."] <- round(stool_perm_p[2], 3)

stool_adonis_df

# Combine plot and table ----

stool_pcoa_traj_plot_permanova <- ggarrange(stool_pcoa_traj_plot,
                                            ggtexttable(stool_adonis_df),
                                            ncol = 1,
                                            heights = c(3, 1))

stool_pcoa_traj_plot_permanova

writeLines(capture.output(sessionInfo()), "output/session_info/stool_pcoa_sessionInfo.txt")

# Uncomment to save plot
# ggsave("output/figures/metabolomics/stool_pcoa_traj_plot.pdf",
#        stool_pcoa_traj_plot_permanova,
#        dpi = 400,
#        height = 6.2,
#        width = 7.6)

