# Alien Bees – Native and Invasive Distributions

## Overview
This repository contains an R workflow to investigate the native and invasive distributions of alien bee species, focusing on climatic niche dynamics and the ecological, geographical and phylogenetic factors associated with invasion.

**Associated publication:**

Title: To be added

Authors: To be added

Journal: To be added

Year: To be added

DOI: To be added



## Workflow

The script is organised into six main modules:

### 0 – Environment Preparation
- Install and load required R packages.
- Set up the working directory and output folders.

### 1 – Download Records
- Download occurrence records from GBIF and ALA.
- Clean, merge and filter records, removing duplicates and unreliable observations.
- Retain species with at least 30 records.

### 2 – Assign Native and Invasive Distributions
- Classify occurrence records as native or invasive using species metadata and geographical information.
- Retain species with at least 15 records in each area.
- Extract climatic variables and elevation.

### 3 – Mapping
- Generate distribution maps for each species.
- Produce global heatmaps of native and invasive records.

### 4 – Niche Modelling
- Perform PCA-based climatic niche analyses.
- Calculate niche overlap, expansion, unfilling and stability.
- Test niche equivalency and similarity, and calculate spatial range metrics.

### 5 – Models
- Fit statistical models to investigate the factors associated with niche dynamics.
- Perform model selection and averaging using AICc.

### 6 – Plots
- Visualise niche metrics and model results.
- Explore relationships between niche dynamics and ecological and geographical predictors.

## Required Files

The following files must be available in the working directory:

- **Alien-bees.xlsx** – Excel workbook containing the species metadata and data used for statistical models (sheets: `Metadata` and `Data`).
- **Bee_Tree.nwk** – Phylogenetic tree used for phylogenetic analyses.

## Output

The script automatically creates three folders:

- `rawdata/` – Downloaded, cleaned and processed datasets.
- `figures/` – Distribution maps, heatmaps and niche plots.
- `results/` – Statistical and modelling outputs.

## Requirements

The workflow uses several R packages, including:

- **Data handling:** `tidyverse`, `dplyr`, `readxl`, `openxlsx`
- **Occurrence data:** `rgbif`, `galah`, `BeeBDC`
- **Spatial analyses:** `sf`, `terra`, `geodata`, `geosphere`
- **Niche modelling:** `ade4`, `ecospat`
- **Phylogenetic analyses:** `ape`, `phytools`, `phylolm`, `MuMIn`
- **Visualisation:** `ggplot2`, `viridis`, `patchwork`

All required packages are installed automatically in Section 0.

## Contact

Andrea Ferrari: a.ferrari.research@gmail.com

## Citation

If you use this workflow, please cite:

[Insert publication reference]
