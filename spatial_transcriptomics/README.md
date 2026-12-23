# Spatial transcriptomics

Human and mouse spatial transcriptomics analyses using Bruker GeoMx Digital Spatial Profiler (DSP).

## Folder contents

The `Human/` and `Mouse/` folders contain the following structure.

| Path | Contents |
|------|----------|
| `input_files/` | Objects with counts and metadata |
| `gene_sets/` | Gene sets used for enrichment analyses |
| `metabolomics/` | Serum and stool metabolomic results computed in `metabolomics/` for heatmap generation (human only) |
| `scripts/` | Numbered scripts |
| `src/` | libraries and shared functions |
| `renv/` | R environment configuration |
| `renv.lock` | R and package versions |

## Analyses

| Analysis | Human | Mouse |
|----------|-------|-------|
| Quality control and normalization | Whole transcriptome | Whole transcriptome |
| Differential gene expression | Post: by arm | By diet |
| Gene set enrichment | Gene Ontology biological processes | Gene Ontology biological processes |
| Immune deconvolution | MCP-counter | mMCP-counter |
| Metabolomics | Serum and stool heatmaps | — |

## Running the analyses

Set the working directory to `Human/` or `Mouse/`. Restore the package environment separately for each project.

### First-time setup

```r
source("renv/activate.R")
renv::restore()
```
Run the scripts in `scripts/` in numerical order.
