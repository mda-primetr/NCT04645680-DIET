library(readxl)
library(dplyr)
library(tibble)
library(ggplot2)
library(ggpubr)
library(vegan)
library(permute)

# Load data ----

serum_selected_samples <- read_excel(
  "data/serum_metabolomics_data.xlsx",
  sheet = "global"
) %>%
  filter(!is.na(timepoint_sub))

meta_cols <- c("sample_id", "patient", "arm", "response", "timepoint", "week", "timepoint_sub")
serum_markers <- setdiff(names(serum_selected_samples), meta_cols)

# Define color palette ----

arm_pal <- c("Control" = '#a3c14a',
             "High fiber" = '#2c5e2e')

# Build log2 marker matrix (drop markers with NA, non-positive, or constant values) ----

serum_metab_mat <- serum_selected_samples %>%
  dplyr::select(dplyr::all_of(serum_markers)) %>%
  as.matrix()

rownames(serum_metab_mat) <- serum_selected_samples$sample_id

serum_keep <- apply(serum_metab_mat, 2, function(x) all(!is.na(x) & x > 0) && sd(x) > 0)

serum_metab_mat <- log2(serum_metab_mat[, serum_keep])

# PCoA ----

serum_metab_dist <- dist(scale(serum_metab_mat), method = "euclidean")

serum_metab_pcoa <- cmdscale(serum_metab_dist, k = 2, eig = TRUE)

serum_pct_var <- 100 * serum_metab_pcoa$eig[1:2] / sum(serum_metab_pcoa$eig[serum_metab_pcoa$eig > 0])

serum_pcoa_df_traj <- serum_metab_pcoa$points %>%
  as.data.frame() %>%
  setNames(c("axis_1", "axis_2")) %>%
  tibble::rownames_to_column("sample_id") %>%
  dplyr::left_join(dplyr::select(serum_selected_samples, sample_id, patient, arm, timepoint_sub),
                   by = "sample_id") %>%
  dplyr::mutate(timepoint_sub = factor(timepoint_sub,
                                       levels = c("SCRN", "RI", "MOI", "EOI"))) %>%
  dplyr::arrange(patient, timepoint_sub)

# PCoA plot: SCRN -> RI -> MOI -> EOI trajectory per patient, faceted by arm ----

serum_timepoint_sub_shapes <- c("SCRN" = 16, "RI" = 17, "MOI" = 18, "EOI" = 15)

serum_pcoa_traj_plot <- serum_pcoa_df_traj %>%
  ggplot(aes(x = axis_1, y = axis_2)) +
  geom_path(aes(group = patient, color = arm),
            arrow = arrow(length = unit(0.25, "cm"), type = "closed"),
            alpha = 0.4,
            linewidth = 0.4) +
  geom_point(aes(shape = timepoint_sub, color = arm), size = 1.5) +
  facet_wrap(~ arm) +
  scale_color_manual(values = arm_pal) +
  scale_shape_manual(values = serum_timepoint_sub_shapes) +
  theme_classic() +
  labs(x = paste0("PCoA Axis 1 (", formatC(serum_pct_var[1], digits = 2, format = "f"), "%)"),
       y = paste0("PCoA Axis 2 (", formatC(serum_pct_var[2], digits = 2, format = "f"), "%)"),
       shape = "Timepoint",
       color = "Arm") +
  ggtitle("Serum global metabolomics")

serum_pcoa_traj_plot

# PERMANOVA: timepoint_sub * arm ----

serum_permanova_meta <- serum_selected_samples %>%
  dplyr::slice(match(labels(serum_metab_dist), sample_id)) %>%
  dplyr::select(sample_id, patient, arm, timepoint_sub) %>%
  dplyr::mutate(timepoint_sub = factor(timepoint_sub, levels = c("SCRN", "RI", "MOI", "EOI")),
                arm = factor(arm),
                patient = factor(patient))

## Within-patient permutation (valid for timepoint_sub) ----

set.seed(123)

serum_adonis_res <- vegan::adonis2(serum_metab_dist ~ timepoint_sub * arm,
                                   data = serum_permanova_meta,
                                   permutations = permute::how(blocks = serum_permanova_meta$patient,
                                                               nperm = 999),
                                   by = "terms")

serum_adonis_df <- serum_adonis_res %>%
  data.frame() %>%
  dplyr::mutate(dplyr::across(-Df, \(x) round(x, digits = 3)))

## Whole-patient permutation (valid for arm and timepoint_sub:arm) ----

serum_patient_arm <- serum_permanova_meta %>%
  dplyr::distinct(patient, arm)

serum_term_F <- function(meta) {
  res <- vegan::adonis2(serum_metab_dist ~ timepoint_sub * arm,
                        data = meta,
                        by = "terms",
                        permutations = 2)
  res$F[rownames(res) %in% c("arm", "timepoint_sub:arm")]
}

serum_obs_F <- serum_term_F(serum_permanova_meta)

set.seed(123)

n_perm <- 999

serum_perm_F <- replicate(n_perm, {
  shuffled <- serum_patient_arm %>%
    dplyr::mutate(arm = sample(arm))
  meta_perm <- serum_permanova_meta %>%
    dplyr::mutate(arm = shuffled$arm[match(patient, shuffled$patient)])
  serum_term_F(meta_perm)
})

serum_perm_p <- (rowSums(serum_perm_F >= serum_obs_F) + 1) / (n_perm + 1)

serum_adonis_df["arm", "Pr..F."] <- round(serum_perm_p[1], 3)
serum_adonis_df["timepoint_sub:arm", "Pr..F."] <- round(serum_perm_p[2], 3)

serum_adonis_df

# Combine plot and table ----

serum_pcoa_traj_plot_permanova <- ggarrange(serum_pcoa_traj_plot,
                                            ggtexttable(serum_adonis_df),
                                            ncol = 1,
                                            heights = c(3, 1))

serum_pcoa_traj_plot_permanova

# Save session info
writeLines(capture.output(sessionInfo()), "output/session_info/serum_pcoa_sessionInfo.txt")
# Uncomment to save plot
# ggsave("output/figures/metabolomics/serum_pcoa_traj_plot.pdf",
#        serum_pcoa_traj_plot_permanova,
#        dpi = 400,
#        height = 6.2,
#        width = 7.6)
