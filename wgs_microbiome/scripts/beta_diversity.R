library(dplyr)
library(phyloseq)
library(microViz)
library(vegan)
library(ape)
library(ggplot2)
library(ggpubr)
library(lme4)
library(car)
library(emmeans)
library(permute)

# Palettes ----
arm_pal <- c("Control" = '#a3c14a',
             "High fiber" = '#2c5e2e')

timepoint_sub_shapes <- c("SCRN" = 16, "RI" = 17, "MOI" = 18, "EOI" = 15)


# Shared data: subset to SCRN, RI, MOI, EOI ----
physeq_sub <- readRDS("data/phyloseq_rarefied.rds") %>%
  ps_filter(timepoint_sub %in% c("SCRN", "RI", "MOI", "EOI"))

metadata_sub <- physeq_sub %>%
  sample_data() %>%
  data.frame()

otu_mat_sub <- physeq_sub %>%
  otu_table() %>%
  as.matrix() %>%
  t()

dist_sub <- vegan::vegdist(otu_mat_sub, method = "bray")
dist_sub_mat <- as.matrix(dist_sub)

arm_summary_sub <- metadata_sub[, c("patient", "arm")] %>%
  distinct()


# ---------------------------------------------------------------------------
# Panel b: PCoA trajectory, SCRN -> RI -> MOI -> EOI, faceted by arm
# ---------------------------------------------------------------------------

pcoa_sub <- ape::pcoa(dist_sub)

pcoa_df <- data.frame(sample = row.names(pcoa_sub$vectors),
                      axis_1 = pcoa_sub$vectors[, 1],
                      axis_2 = pcoa_sub$vectors[, 2]) %>%
  right_join(metadata_sub, by = "sample") %>%
  mutate(timepoint_sub = factor(timepoint_sub, levels = c("SCRN", "RI", "MOI", "EOI"))) %>%
  arrange(patient, timepoint_sub)

# PERMANOVA (no week) ----

# adonis2 matches metadata to the distance matrix by row position, not by name,
# so align the metadata to the order of dist_sub (pcoa_df is re-sorted for plotting)
adonis_meta <- pcoa_df[match(labels(dist_sub), pcoa_df$sample), ]
stopifnot(all(labels(dist_sub) == adonis_meta$sample))

## Within-patient permutation (valid for timepoint_sub and arm:timepoint_sub) ----
set.seed(123)
adonis_out <- vegan::adonis2(
  dist_sub ~ arm * timepoint_sub,
  data = adonis_meta,
  by = "terms",
  permutations = permute::how(blocks = adonis_meta$patient, nperm = 999)
)

adonis_df <- adonis_out %>%
  data.frame() %>%
  mutate_all(~ round(., 3))

## Whole-patient permutation (valid for arm) ----
# arm is constant within patient, so within-patient permutation can't test it;
# shuffle arm labels across whole patients instead, keeping each patient's
# samples together
patient_arm <- adonis_meta %>%
  distinct(patient, arm)

arm_F <- function(meta) {
  res <- vegan::adonis2(dist_sub ~ arm * timepoint_sub,
                        data = meta,
                        by = "terms",
                        permutations = 2)
  res$F[rownames(res) == "arm"]
}

obs_F <- arm_F(adonis_meta)

set.seed(123)
n_perm <- 999

perm_F <- replicate(n_perm, {
  shuffled <- patient_arm %>%
    mutate(arm = sample(arm))
  meta_perm <- adonis_meta %>%
    mutate(arm = shuffled$arm[match(patient, shuffled$patient)])
  arm_F(meta_perm)
})

arm_p <- (sum(perm_F >= obs_F) + 1) / (n_perm + 1)

adonis_df["arm", "Pr..F."] <- round(arm_p, 3)

pcoa_traj_plot <- pcoa_df %>%
  ggplot(aes(x = axis_1, y = axis_2)) +
  geom_path(aes(group = patient, color = arm),
            arrow = arrow(length = unit(0.25, "cm"), type = "closed"),
            alpha = 0.4,
            linewidth = 0.4) +
  geom_point(aes(shape = timepoint_sub, color = arm), size = 1.5) +
  facet_wrap(~ arm) +
  scale_color_manual(values = arm_pal) +
  scale_shape_manual(values = timepoint_sub_shapes) +
  theme_classic() +
  labs(x = paste0("PCoA Axis 1 (",
                  formatC(pcoa_sub$values$Relative_eig[1] * 100, digits = 2, format = "f"), "%)"),
       y = paste0("PCoA Axis 2 (",
                  formatC(pcoa_sub$values$Relative_eig[2] * 100, digits = 2, format = "f"), "%)"),
       shape = "Timepoint",
       color = "Arm")

pcoa_traj_plot

pcoa_traj_plot_anova <- ggarrange(pcoa_traj_plot,
                                  ggtexttable(adonis_df),
                                  ncol = 1,
                                  heights = c(3, 1))
pcoa_traj_plot_anova

# ggsave("output/figures/taxa/beta_diversity/pcoa_traj_plot.pdf",
#        pcoa_traj_plot_anova,
#        dpi = 400,
#        height = 6.2,
#        width = 7.6)


# Figure 2c ----


# Per-patient distance from each patient's own SCRN sample
calc_dist_from_scrn_sub <- function(dist_mat, metadata) {
  dist_subset <- data.frame()
  
  for (patient in unique(metadata$patient)) {
    patient_metadata <- metadata[metadata$patient == patient, ]
    patient_metadata <- patient_metadata[order(patient_metadata$days), ]
    
    scrn_rows <- patient_metadata[patient_metadata$timepoint_sub == "SCRN", ]
    if (nrow(scrn_rows) == 0) next
    scrn_sample <- rownames(scrn_rows)[1]
    
    other_rows <- patient_metadata[patient_metadata$timepoint_sub != "SCRN", ]
    if (nrow(other_rows) == 0) next
    
    for (i in seq_len(nrow(other_rows))) {
      current_sample <- rownames(other_rows)[i]
      
      temp_df <- data.frame(
        current_sample   = current_sample,
        reference_sample = scrn_sample,
        distance         = dist_mat[current_sample, scrn_sample],
        patient          = patient,
        timepoint_sub    = as.character(other_rows$timepoint_sub[i])
      )
      
      dist_subset <- rbind(dist_subset, temp_df)
    }
  }
  
  dist_subset
}

dist_df_scrn_sub <- calc_dist_from_scrn_sub(dist_sub_mat, metadata_sub) %>%
  left_join(arm_summary_sub, by = "patient") %>%
  mutate(patient = as.factor(patient),
         timepoint_sub = factor(timepoint_sub, levels = c("RI", "MOI", "EOI")))

# Model + emmeans + contrasts vs RI, within each arm
run_scrn_sub_model <- function(df) {
  df <- droplevels(df)
  
  mod <- lmer(distance ~ arm * timepoint_sub + (1 | patient), data = df)
  
  anova_tab <- Anova(mod, type = 3) %>%
    data.frame() %>%
    rename(p_value = `Pr..Chisq.`) %>%
    mutate(Chisq = round(Chisq, digits = 2),
           p_value = ifelse(p_value < 0.0001, "<0.0001", round(p_value, digits = 4)))
  
  emm_by_arm <- emmeans(mod, ~ timepoint_sub | arm)
  emm_by_arm_df <- emm_by_arm %>%
    summary(infer = TRUE) %>%
    data.frame()
  
  contrast_df <- contrast(emm_by_arm, method = "trt.vs.ctrl", ref = "RI",
                          by = "arm", adjust = "fdr") %>%
    summary(infer = TRUE) %>%
    data.frame() %>%
    mutate(
      group1 = "RI",
      group2 = trimws(sub("^\\(?(.*) - RI\\)?$", "\\1", contrast)),
      p.adj  = p.value,
      p.adj.label = sprintf("%.4f", p.value)
    )
  
  list(model = mod, anova = anova_tab, emm_by_arm_df = emm_by_arm_df, contrast_df = contrast_df)
}

results_scrn_sub <- run_scrn_sub_model(dist_df_scrn_sub)
results_scrn_sub$anova

# Plot
plot_scrn_sub_emmeans <- function(res, y_lab, raw_df) {
  
  tp_order <- c("RI", "MOI", "EOI")
  
  emm_df <- res$emm_by_arm_df %>%
    mutate(timepoint_sub = factor(timepoint_sub, levels = tp_order))
  
  y_max <- max(emm_df$upper.CL, na.rm = TRUE)
  step  <- y_max * 0.12
  
  contrast_df <- res$contrast_df %>%
    filter(!is.na(p.adj)) %>%
    mutate(group2 = factor(group2, levels = tp_order)) %>%
    group_by(arm) %>%
    arrange(group2, .by_group = TRUE) %>%
    mutate(y.position = y_max + step * row_number()) %>%
    ungroup()
  
  raw_df <- raw_df %>%
    mutate(timepoint_sub = factor(timepoint_sub, levels = tp_order))
  
  emm_df %>%
    ggplot(aes(x = timepoint_sub, y = emmean, color = arm)) +
    geom_jitter(data = raw_df, aes(y = distance),
                width = 0.15, height = 0, alpha = 0.25, size = 1) +
    geom_pointrange(aes(ymin = lower.CL, ymax = upper.CL), size = 0.6) +
    facet_wrap(~ arm, ncol = 2) +
    scale_color_manual(values = arm_pal) +
    theme_classic(base_size = 14) +
    labs(y = y_lab, x = "Timepoint", color = "Arm") +
    stat_pvalue_manual(contrast_df,
                       label = "p.adj.label",
                       xmin = "group1",
                       xmax = "group2",
                       y.position = "y.position",
                       tip.length = 0.01,
                       color = "black")
}

dist_plot_scrn_sub <- plot_scrn_sub_emmeans(
  results_scrn_sub,
  "Distance from screening (SCRN)",
  raw_df = dist_df_scrn_sub
)
dist_plot_scrn_sub


# Uncomment to save plot
# ggsave("output/figures/beta_diversity/dist_from_scrn_sub.pdf",
#        dist_plot_scrn_sub,
#        height = 5.5,
#        width = 8)










# ---------------------------------------------------------------------------
# Panel a: PCoA at SCRN, ellipses by arm
# ---------------------------------------------------------------------------

# Load the rarefied version that includes all SCRN samples before patient filtering
physeq_scrn <- readRDS("data/phyloseq_rarefied_unfiltered.rds") %>%
  ps_filter(timepoint == "SCRN")


metadata_scrn <- physeq_scrn %>%
  sample_data() %>%
  data.frame()

dist_scrn <- physeq_scrn %>%
  otu_table() %>%
  as.matrix() %>%
  t() %>%
  vegan::vegdist(method = "bray")

pcoa_scrn <- ape::pcoa(dist_scrn)

pcoa_df_scrn <- data.frame(sample = row.names(pcoa_scrn$vectors),
                           axis_1 = pcoa_scrn$vectors[, 1],
                           axis_2 = pcoa_scrn$vectors[, 2]) %>%
  right_join(metadata_scrn, by = "sample")

# PERMANOVA, no patient strata (one sample per patient at SCRN)
# metadata must be in the same order as dist_scrn
stopifnot(all(labels(dist_scrn) == pcoa_df_scrn$sample))
set.seed(123)
adonis_out_scrn <- vegan::adonis2(
  dist_scrn ~ arm,
  data = pcoa_df_scrn,
  by = "terms",
  permutations = 999
)

adonis_df_scrn <- adonis_out_scrn %>%
  data.frame() %>%
  mutate_all(~ round(., 3))

pcoa_scrn_plot <- pcoa_df_scrn %>%
  ggplot(aes(x = axis_1, y = axis_2, color = arm)) +
  geom_point(size = 2) +
  stat_ellipse(aes(group = arm)) +
  scale_color_manual(values = arm_pal) +
  theme_classic() +
  labs(x = paste0("PCoA Axis 1 (",
                  formatC(pcoa_scrn$values$Relative_eig[1] * 100, digits = 2, format = "f"), "%)"),
       y = paste0("PCoA Axis 2 (",
                  formatC(pcoa_scrn$values$Relative_eig[2] * 100, digits = 2, format = "f"), "%)"),
       color = "Arm")

# Create version with anova table
pcoa_scrn_plot_anova <- ggarrange(pcoa_scrn_plot,
                                  NULL,
                                  ggtexttable(adonis_df_scrn,
                                              theme = ttheme(base_size = 9)),
                                  ncol = 1,
                                  heights = c(3, 0.3, 1))
pcoa_scrn_plot_anova

#Uncomment to save plot
# ggsave("output/figures/taxa/beta_diversity/beta_arm_scrn.pdf",
#        pcoa_scrn_plot_anova,
#        height = 6.3,
#        width = 6.3)




# Save session info
writeLines(capture.output(sessionInfo()), "output/session_info/beta_diversity_sessionInfo.txt")