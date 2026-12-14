# DCA/CA ratio, DCA and CA, SERUM (targeted) ----


library(tidyverse)
library(readxl)
library(glmmTMB)
library(emmeans)
library(car)

arm_pal <- c("Control" = '#a3c14a',
             "High fiber" = '#2c5e2e')
# Paths ----
data_file_serum <- "data/serum_metabolomics_data.xlsx"
fig_dir_serum   <- "output/figures/ratios/serum"
tab_dir_serum   <- "output/tables/ratios/serum"
dir.create(fig_dir_serum, recursive = TRUE, showWarnings = FALSE)
dir.create(tab_dir_serum, recursive = TRUE, showWarnings = FALSE)

# Settings ----
meta_cols <- c("sample_id", "patient", "arm", "response", "timepoint", "week", "timepoint_sub")
tp_levels <- c("SCRN", "RI", "MOI", "EOI")



# lower-case full name or acronym -> acronym (so either naming in the sheet works)
ba_map <- c("deoxycholic acid" = "DCA", "dca" = "DCA",
            "cholic acid"      = "CA",  "ca"  = "CA")

outcome_levels <- c("DCA/CA", "DCA", "CA")

# Data ----
ba_df_serum <- read_excel(data_file_serum, sheet = "ba") %>%
  mutate(patient       = factor(patient),
         arm           = factor(arm, levels = c("Control", "High fiber")),
         timepoint_sub = factor(timepoint_sub, levels = tp_levels)) %>%
  pivot_longer(-all_of(meta_cols), names_to = "metabolite", values_to = "concentration") %>%
  mutate(acronym = unname(ba_map[tolower(trimws(metabolite))])) %>%
  filter(!is.na(acronym))

stopifnot(all(c("DCA", "CA") %in% ba_df_serum$acronym))

ba_wide_serum <- ba_df_serum %>%
  select(sample_id, patient, arm, timepoint_sub, acronym, concentration) %>%
  pivot_wider(names_from = acronym, values_from = concentration)

# Outcomes (ratio + absolute values) ----
outcome_long_serum <- ba_wide_serum %>%
  transmute(patient, arm, timepoint_sub,
            `DCA/CA` = DCA / CA, DCA, CA) %>%
  pivot_longer(all_of(outcome_levels), names_to = "outcome", values_to = "value") %>%
  mutate(outcome = factor(outcome, levels = outcome_levels)) %>%
  filter(is.finite(value), value > 0) %>%
  droplevels()

# samples per outcome after dropping NA / non-positive values
print(count(outcome_long_serum, outcome), n = Inf)

# Models ----
fits_serum <- outcome_long_serum %>%
  group_by(outcome) %>%
  nest() %>%
  mutate(
    model     = map(data, \(d) glmmTMB(value ~ arm * timepoint_sub + (1 | patient),
                                       family = Gamma(link = "log"), data = d)),
    anova_tab = map(model, \(m) car::Anova(m)),
    p_int     = map_dbl(anova_tab, \(a) a["arm:timepoint_sub", "Pr(>Chisq)"]),
    emm       = map(model, \(m) as_tibble(emmeans(m, ~ arm | timepoint_sub, type = "response")))
  ) %>%
  ungroup() %>%
  arrange(outcome)

# full Anova output, one row per outcome and term
anova_serum <- fits_serum %>%
  mutate(tab = map(anova_tab, \(a) as_tibble(a, rownames = "term"))) %>%
  select(outcome, tab) %>%
  unnest(tab) %>%
  group_by(term) %>%
  mutate(p_fdr = p.adjust(`Pr(>Chisq)`, method = "BH")) %>%
  ungroup()

# pairwise comparisons (unadjusted p, then BH within comparison type)
contrasts_serum <- bind_rows(
  fits_serum %>%
    mutate(res = map(model, \(m) as_tibble(
      pairs(emmeans(m, ~ timepoint_sub | arm), type = "response", adjust = "none")))) %>%
    select(outcome, res) %>% unnest(res) %>%
    mutate(comparison = "timepoints within arm"),
  fits_serum %>%
    mutate(res = map(model, \(m) as_tibble(
      pairs(emmeans(m, ~ arm | timepoint_sub), type = "response", adjust = "none")))) %>%
    select(outcome, res) %>% unnest(res) %>%
    mutate(comparison = "arms within timepoint")
) %>%
  group_by(comparison) %>%
  mutate(p_fdr = p.adjust(p.value, method = "BH")) %>%
  ungroup() %>%
  mutate(group = coalesce(as.character(arm), as.character(timepoint_sub))) %>%
  select(outcome, comparison, group, contrast, ratio, SE, z.ratio, p.value, p_fdr)

emm_serum <- fits_serum %>% select(outcome, emm) %>% unnest(emm)

# Plot ----
int_serum <- fits_serum %>%
  transmute(outcome,
            label = paste0("p = ", format.pval(p_int, digits = 2, eps = 0.001)))

x_off <- c("Control" = -0.125, "High fiber" = 0.125)   # dodge width 0.5, 2 arms
tp_levels_serum <- levels(emm_serum$timepoint_sub)

y_info_serum <- emm_serum %>%
  group_by(outcome) %>%
  summarise(y_top = max(asymp.UCL), span = max(asymp.UCL) - min(asymp.LCL), .groups = "drop")

# brackets for nominal p < 0.05
sig_serum <- contrasts_serum %>%
  filter(p.value < 0.05) %>%
  separate(contrast, into = c("g1", "g2"), sep = " / ", remove = FALSE) %>%
  mutate(
    x1 = if_else(comparison == "timepoints within arm",
                 match(g1, tp_levels_serum) + unname(x_off[group]),
                 match(group, tp_levels_serum) + unname(x_off[g1])),
    x2 = if_else(comparison == "timepoints within arm",
                 match(g2, tp_levels_serum) + unname(x_off[group]),
                 match(group, tp_levels_serum) + unname(x_off[g2])),
    stars = case_when(p.value < 0.001 ~ "***", p.value < 0.01 ~ "**", TRUE ~ "*")
  ) %>%
  left_join(y_info_serum, by = "outcome") %>%
  mutate(bracket_col = if_else(comparison == "timepoints within arm", group, "Between arms"),
         tick = 0.015 * span) %>%
  group_by(outcome) %>%
  arrange(abs(x2 - x1), x1, .by_group = TRUE) %>%   # shortest brackets lowest
  mutate(y = y_top + 0.07 * span * row_number()) %>%
  ungroup()

facet_labs <- c("DCA/CA" = "DCA/CA ratio", "DCA" = "DCA", "CA" = "CA")

dca_ca_plot_serum <- ggplot(emm_serum, aes(timepoint_sub, response, color = arm, group = arm)) +
  geom_line(position = position_dodge(width = 0.5)) +
  geom_pointrange(aes(ymin = asymp.LCL, ymax = asymp.UCL),
                  position = position_dodge(width = 0.5)) +
  geom_segment(data = sig_serum, aes(x = x1, xend = x2, y = y, yend = y, color = bracket_col),
               inherit.aes = FALSE, linewidth = 0.5, show.legend = FALSE) +
  geom_segment(data = sig_serum, aes(x = x1, xend = x1, y = y - tick, yend = y, color = bracket_col),
               inherit.aes = FALSE, linewidth = 0.5, show.legend = FALSE) +
  geom_segment(data = sig_serum, aes(x = x2, xend = x2, y = y - tick, yend = y, color = bracket_col),
               inherit.aes = FALSE, linewidth = 0.5, show.legend = FALSE) +
  geom_text(data = sig_serum, aes(x = (x1 + x2) / 2, y = y, label = stars),
            inherit.aes = FALSE, vjust = 0.5, size = 4) +
  geom_text(data = int_serum, aes(label = label),
            x = Inf, y = Inf, hjust = 1.05, vjust = 1.4,
            size = 3, inherit.aes = FALSE) +
  facet_wrap(~ outcome, scales = "free_y", nrow = 1,
             labeller = as_labeller(facet_labs)) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) +
  scale_color_manual(values = c(arm_pal, "Between arms" = "#0072B2"),
                     breaks = names(arm_pal)) +
  labs(x = NULL, y = "Estimated marginal mean", color = NULL,
       caption = paste0("p values in each panel are for the arm x timepoint interaction (Wald chi-square test).\n",
                        "Brackets mark pairwise comparisons with nominal p < 0.05 (* < 0.05, ** < 0.01, *** < 0.001), ",
                        "not adjusted for multiple testing.\n",
                        "Bracket color indicates the arm compared across timepoints; blue brackets compare arms.")) +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        plot.caption = element_text(hjust = 0)) +
  ggtitle("DCA/CA serum targeted")

dca_ca_plot_serum

# Save session info
writeLines(capture.output(sessionInfo()), "output/session_info/ba_ratio_sessionInfo.txt")


# Save results ----
# graphics.off()
# ggsave(file.path(fig_dir_serum, "dca_ca_serum_plot.pdf"),
#        dca_ca_plot_serum, height = 4.5, width = 10)
# 
# write_csv(contrasts_serum, file.path(tab_dir_serum, "dca_ca_serum_contrasts.csv"))
# write_csv(anova_serum,     file.path(tab_dir_serum, "dca_ca_serum_anova.csv"))
# write_csv(emm_serum,       file.path(tab_dir_serum, "dca_ca_serum_emmeans.csv"))