# This file uploads the microbiome-related files and creates a phyloseq object for downstream analyses

library(tidyverse)
library(phyloseq)
library(ape)
library(readxl)
# Import metadata

metadata <- read.csv("data/metadata.csv") %>%
  mutate(arm = factor(arm,
                      levels = c("Control", "High fiber")
  ),
  patient = factor(patient),
  timepoint = factor(
    timepoint,
    levels = c("SCRN", "RI", paste0("W", sort(unique(week[week > 0]))), "FUP")  # Arrange the timepoint factor levels
  ),
  timepoint_sub = factor(
    timepoint_sub,
    levels = c("SCRN", "RI", "MOI", "EOI")
  ),
  response = factor(response,
                    levels = c("NR",
                               "R")),
  rownames = sample 
  )%>%
  filter(timepoint != "OOW", # Remove samples collected after end of intervention
         timepoint != "FUP") %>%
  column_to_rownames("rownames") 


# Extract unique on-treatment timepoints
intervention_timepoints <- metadata %>%
  distinct(timepoint) %>%
  filter(timepoint != "SCRN") %>%
  droplevels() %>%
  pull()

# Find patients that only have 1 WGS sample on intervention
pts_to_exclude <- metadata %>%
  group_by(patient) %>%
  filter(n_distinct(timepoint[timepoint %in% intervention_timepoints]) < 2)  %>%
  distinct(patient) %>%
  pull()

# Get final metadata that excludes these patients
metadata_filtered <- metadata %>%
  filter(!(patient %in% pts_to_exclude)) %>%
  sample_data()

# Import metaphlan output
wgs_data <- read.csv("data/wgs_data.csv") 

# Extract taxonomy table from metaphlan output
tax <- wgs_data %>%
  dplyr::select(kingdom:id) %>%
  mutate(
    id = as.character(id), # Convert to character to prevent as.matrix adding white space
    rownames = id) %>%
  column_to_rownames(var = "rownames") %>%
  as.matrix() %>%
  tax_table()

# Extact community matrix from metaphlan output
community_matrix <- wgs_data %>%
  dplyr::select(-c(kingdom:species)) %>%
  # dplyr::mutate(Taxid = paste0("Taxid", 1:nrow(t4) - 1)) %>%
  column_to_rownames(var = "id") %>%
  as.matrix() %>%
  otu_table(taxa_are_rows = TRUE)

# Load phylogenetic tree
library(ape)
tree <- ape::read.tree("data/phy_tree.tree")

# Create phyloseq objects

## Unfiltered
physeq_unrarefied_unfiltered <- phyloseq(tax,
                                         sample_data(metadata),
                                         community_matrix,
                                         tree)

# Save unrarefied phyloseq object
saveRDS(physeq_unrarefied_unfiltered,
        "data/phyloseq_unrarefied_unfiltered.rds")


# Create rarefied phyloseq object
physeq_rarefied_unfiltered <- rarefy_even_depth(physeq_unrarefied_unfiltered,
                                                rngseed = 2508)

# Save rarefied phyloseq object
saveRDS(physeq_rarefied_unfiltered,
        "data/phyloseq_rarefied_unfiltered.rds")





## Filtered
physeq_unrarefied_filtered <- phyloseq(tax,
                                       metadata_filtered,
                                       community_matrix,
                                       tree)

# Save unrarefied phyloseq object
saveRDS(physeq_unrarefied_filtered,
        "data/phyloseq_unrarefied.rds")


# Create rarefied phyloseq object
physeq_rarefied_filtered <- rarefy_even_depth(physeq_unrarefied_filtered,
                                              rngseed = 2508)

# Save rarefied phyloseq object
saveRDS(physeq_rarefied_filtered,
        "data/phyloseq_rarefied.rds")

# Save session info
writeLines(capture.output(sessionInfo()), "output/session_info/create_phyloseq_sessionInfo.txt")
