# Metabolomics

Serum and stool metabolomics analyses for the DIET 2.0 trial (Control vs High fiber arm, sampled at screening, run-in, mid-intervention and end of intervention).

This folder is a self-contained R project. Open `metabolomics.Rproj` before running any script, because all paths are relative to this folder.

Plots are not included in this repository. The scripts regenerate them, and the `ggsave()` and `write` lines at the end of some scripts are commented out, so uncomment them to write figures or tables.

## Structure

```
metabolomics/
├── metabolomics.Rproj
├── data/
│   ├── serum_metabolomics_data.xlsx
│   └── stool_metabolomics_data.xlsx
├── scripts/
│   ├── differential_metabolite_analysis.R
│   ├── serum_bile_acid_ratio.R
│   ├── serum_metabolomics_pcoa.R
│   └── stool_metabolomics_pcoa.R
└── output/
    ├── tables/
    │   ├── global/      limma results for the untargeted metabolome
    │   └── ratios/      bile acid ratio models (serum)
    └── session_info/    sessionInfo() written by each script
```

## Data

Each workbook has one sheet per panel and the same sample metadata columns in every sheet:

| Sheet | Contents |
|---|---|
| `global` | Untargeted metabolomics intensities, one column per metabolite |
| `ba` | Targeted bile acids |
| `scfa` | Short-chain fatty acids (not used by the current scripts) |

Metadata columns: `sample_id`, `patient`, `arm`, `response`, `timepoint`, `week`, `timepoint_sub`.

The workbooks are the compiled, analysis-ready tables. Samples are already selected to the four timepoints (`timepoint_sub`: SCRN, RI, MOI, EOI), one sample per patient per timepoint. The stool Metabolon data are median-scaled with the vendor's minimum imputation already applied.

## Scripts

| Script | Analysis | Writes |
|---|---|---|
| `differential_metabolite_analysis.R` | limma differential analysis of the global metabolome, run for serum and stool. Compares High fiber vs Control at each timepoint, and all pairs of timepoints within each arm | `output/tables/global/results_{serum,stool}_metab_all_comparisons.xlsx` |
| `serum_bile_acid_ratio.R` | Serum DCA/CA ratio, DCA and CA: Gamma mixed models with arm x timepoint, estimated marginal means and pairwise contrasts | `output/tables/ratios/serum/` (anova, contrasts, emmeans CSVs) |
| `serum_metabolomics_pcoa.R` | PCoA trajectories of the serum global metabolome and PERMANOVA | Figure (commented `ggsave`) |
| `stool_metabolomics_pcoa.R` | Same for stool | Figure (commented `ggsave`) |

Scripts are independent and can be run in any order.

### Methods in brief

- **Differential analysis (`differential_metabolite_analysis.R`):** unnamed metabolites (names starting with `X-`) are removed. Non-positive values are treated as missing, metabolites observed in fewer than 50% of samples are dropped, remaining missing values get half-minimum imputation, and values are log2 transformed. Models are limma with `eBayes(trend = TRUE, robust = TRUE)`. Paired timepoint comparisons use patient as a blocking factor and keep only patients with both timepoints. A comparison is skipped if either group has fewer than 3 samples. The results table gives log2 fold change, p-value and BH-adjusted p-value, with a `comparison` column (for example `arm_EOI` or `High_fiber_EOI_vs_SCRN`).
- **Bile acid ratio (`serum_bile_acid_ratio.R`):** `glmmTMB` with a Gamma family and log link, `value ~ arm * timepoint_sub + (1 | patient)`. Interaction tested with a Wald chi-square test. Pairwise p-values are unadjusted, with BH-adjusted values reported within each comparison type.
- **PCoA and PERMANOVA:** log2 intensities of metabolites with no missing values, scaled, Euclidean distance. PERMANOVA of `timepoint_sub * arm` uses within-patient permutations for the timepoint effect and whole-patient permutations of arm labels for the arm and interaction terms.

## Software

R packages are loaded at the top of each script.

| Use | Packages |
|---|---|
| Data and plotting | tidyverse, readxl, writexl, ggplot2, ggpubr |
| Differential analysis | limma |
| Mixed models | glmmTMB, emmeans, car |
| Ordination | vegan, permute |

Each script writes its `sessionInfo()` to `output/session_info/`. Create that folder first if it is missing:

```r
dir.create("output/session_info", showWarnings = FALSE)
```
