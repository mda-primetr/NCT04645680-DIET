# WGS microbiome

Shotgun metagenomic (WGS) microbiome analyses for the DIET 2.0 trial (Control vs High fiber arm, sampled at screening, run-in, mid-intervention and end of intervention).

This folder is a self-contained R project. Open `wgs_microbiome.Rproj` before running any script, because all paths are relative to this folder.

Plots are not included in this repository. The scripts regenerate them, and the `ggsave()` lines are commented out in most scripts, so uncomment them to write figures.

## Structure

```
wgs_microbiome/
├── wgs_microbiome.Rproj
├── data/
│   ├── metadata.csv
│   ├── wgs_data.csv
│   ├── phy_tree.tree
│   ├── phyloseq_*.rds             processed phyloseq objects (4 versions)
│   ├── taxa_guilds.csv
│   ├── immunotherapy_bacteria_of_interest.csv
│   └── Toposcore_species.xlsx
├── scripts/
└── output/
    ├── maaslin/          MaAsLin2 results (species and CAZyme)
    ├── cazy/             CAZyme differential abundance result tables
    ├── ancombc2/         ANCOM-BC2 results (RDS)
    └── session_info/     sessionInfo() written by each script
```

## Data

| File | Contents |
|---|---|
| `metadata.csv` | Sample metadata (`sample`, `patient`, `arm`, `response`, `timepoint`, `timepoint_sub`, `week`, `days`) |
| `wgs_data.csv` | MetaPhlAn profile: taxonomy columns (kingdom to species), a taxon `id`, and one abundance column per sample |
| `phy_tree.tree` | Phylogenetic tree |
| `taxa_guilds.csv` | Species assigned to functional guilds |
| `immunotherapy_bacteria_of_interest.csv` | Immunotherapy-associated taxa (ICB-associated guild) |
| `Toposcore_species.xlsx` | Species in the toposcore signatures (`sig1`, `sig2`) |

Not included: the CAZyme count matrix (`data/cazy_matrix.csv.gz`) is too large for this repository. `differential_abundance_cazyme.R` needs it to run from scratch. Cached MaAsLin2 results are in `output/maaslin/cazy/`.

### Phyloseq objects

`create_phyloseq.R` builds four versions. Samples collected after the end of the intervention are removed from all of them.

| File | Rarefied | Patients excluded |
|---|---|---|
| `phyloseq_unrarefied_unfiltered.rds` | No | None |
| `phyloseq_rarefied_unfiltered.rds` | Yes (seed 2508) | None |
| `phyloseq_unrarefied.rds` | No | Patients with fewer than 2 on-intervention timepoints |
| `phyloseq_rarefied.rds` | Yes (seed 2508) | Patients with fewer than 2 on-intervention timepoints |

The processed objects are included, so `create_phyloseq.R` only needs to be re-run if the inputs change.

## Scripts

| Script | Input object | Analysis |
|---|---|---|
| `create_phyloseq.R` | `metadata.csv`, `wgs_data.csv`, `phy_tree.tree` | Builds and saves the four phyloseq objects |
| `alpha_diversity.R` | rarefied | Inverse Simpson index: linear mixed model (arm x timepoint, patient random effect), Wald chi-square tests and estimated marginal means |
| `beta_diversity.R` | rarefied, rarefied unfiltered | Bray-Curtis PCoA trajectories and PERMANOVA; per-patient distance from screening (Figure 2c) with mixed model and FDR-adjusted contrasts against run-in; PCoA at screening by arm |
| `top_taxa_composition.R` | unrarefied | Top 25 species per sample (remainder pooled as "Other") and average composition of immunotherapy-associated taxa |
| `taxa_guilds_composition.R` | unrarefied | Average composition of functional guilds, including ICB-associated taxa |
| `toposcore.R` | unrarefied | Toposcore signature classification (sig1 / sig2) per sample and proportions by arm and timepoint |
| `differetial_abundance.R` | unrarefied, glommed to species | ANCOM-BC2 for arm at end of intervention; MaAsLin2 (negative binomial, TMM) for screening vs end of intervention within each arm |
| `differential_abundance_cazyme.R` | unrarefied, CAZyme matrix | MaAsLin2 on CAZyme families by arm and by response, at each timepoint and across timepoint pairs within groups |

Run `create_phyloseq.R` first if you need to rebuild the objects. The other scripts are independent.

### Methods in brief

- **Beta diversity:** PERMANOVA of `arm * timepoint_sub` uses within-patient permutations for the timepoint terms and whole-patient permutations of arm labels for arm. The metadata is aligned to the distance matrix before testing. The screening-only PERMANOVA tests arm without strata.
- **Toposcore:** `(n_sig2 / N_sig2 - n_sig1 / N_sig1 + 1) / 2`, where n is the number of signature species detected in a sample and N is the number in the published signature. Gray-zone samples are resolved using Akkermansia muciniphila relative abundance.
- **MaAsLin2 (species):** patient as random effect, separate prevalence and abundance cutoffs for each arm comparison, and results annotated with taxonomy. Volcano plots mark nominal p < 0.05.
- **MaAsLin2 (CAZyme):** linear model on TSS-normalized, log-transformed counts, prevalence cutoff 0.3. Between-group comparisons at each timepoint have no random effect; timepoint comparisons within a group include patient as a random effect. Q-values are recomputed with Benjamini-Hochberg. Set `rerun_maaslin <- TRUE` to refit instead of reading cached results.

## Software

R packages are loaded at the top of each script.

| Use | Packages |
|---|---|
| Data and plotting | tidyverse, ggplot2, ggpubr, ggrepel, ggh4x, readxl, RColorBrewer |
| Microbiome objects and plots | phyloseq, microViz, microbiome, ape |
| Diversity and ordination | vegan, permute |
| Mixed models | lme4, car, emmeans |
| Differential abundance | Maaslin2, ANCOMBC |

Each script writes its `sessionInfo()` to `output/session_info/`. Create that folder first if it is missing:

```r
dir.create("output/session_info", showWarnings = FALSE)
```
