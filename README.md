# MHC_Analysis

This repository contains R and Python scripts, input data, and results supporting the study by Morales-Guerrero *et al.* (2026) on immune-related genomic signatures in the human MHC region.

The repository provides code for:

- Sensitivity analysis of historical predictors.
- Estimation of geographic distance from Africa for each population.
- Extraction of climatic variables across different historical time periods and calculation of principal component scores.
- Estimation of the area under the curve (AUC) for sociopolitical complexity trajectories.
- Selection of genomic control regions matched to the whole MHC and its three subregions by physical length and SNP count.

## Repository structure

| Path | Contents |
| --- | --- |
| `README.md` | Overview of the repository and its analysis workflows. |
| `scripts/` | R scripts for sensitivity analysis, geographic distances, climate extraction, and sociopolitical complexity. |
| `data/` | Input datasets for the R analyses, described below. |
| [`MHC_control_regions/`](MHC_control_regions/) | Python scripts, requirements, documentation, and results for matched genomic control selection. |

## Input data for the R analyses

| File in `data/` | Description |
| --- | --- |
| `predictors.csv` | Predictor dataset used in sensitivity analyses and explanatory models, including climate PCs, the Neolithic–urbanization interval (ΔN–U), pathogen stress, and the domestication index (α). |
| `response_variables.csv` | Genetic response variables, including Tajima's D and heterozygosity. |
| `coords.csv` | Geographic coordinates of the HGDP populations, used to estimate distance from Africa. |
| `bio0000.txt`, `bio1000.txt`, ..., `bio20000.txt` | Text files listing URLs for CHELSA-TraCE21k bioclimatic rasters (bio01–bio19) at 1,000-year intervals from the present to 20,000 years BP. |
| `sociopolitical_timeseries.csv` | PC1 (V1) and PC2 (V2) sociopolitical complexity trajectories for 30 Natural Geographic Areas from Turchin *et al.* (2017), used to estimate AUC. |

## R scripts

### 1. Sensitivity analysis

**Script:** `scripts/01_sensitivity_analysis.R`

Evaluates the sensitivity of selected predictors by adding controlled random error to the variables and re-running the regression models.

**Inputs:** `data/predictors.csv` and `data/response_variables.csv`.

### 2. Distance from Africa

**Script:** `scripts/02_distance_from_africa.R`

Calculates geographic distances from African populations to other populations using predefined waypoints that approximate major human migration routes.

**Input:** `data/coords.csv`.

### 3. Climate extraction and principal component scores

**Script:** `scripts/03_PCA_scores_climate_extraction.R`

Extracts bioclimatic variables (bio01–bio19) across historical time slices and performs principal component analysis (PCA) across all time periods.

**Inputs:** `data/bio0000.txt`, `data/bio1000.txt`, ..., `data/bio20000.txt`.

### 4. Sociopolitical complexity AUC

**Script:** `scripts/04_AUC_sociopolitical_complexity.R`

Calculates the area under the curve for sociopolitical complexity trajectories of the 30 Natural Geographic Areas from Turchin *et al.* (2017).

**Input:** `data/sociopolitical_timeseries.csv`.

## Matched genomic control regions

**Folder:** [`MHC_control_regions/`](MHC_control_regions/)

This workflow identifies genomic control regions comparable to the whole MHC and its three subregions: MHC-I, MHC-II, and MHC-III. These controls provide a basis for evaluating whether patterns observed in the MHC differ from those in other genomic regions of comparable physical length and SNP count.

### Selection workflow

Using HGDP whole-genome VCF files across the 22 autosomes, the Python scripts:

1. Divide chromosomes into windows matching the physical length of each target region.
2. Count unique PASS polymorphic SNP positions using the same criteria for targets and candidate controls.
3. Retain every eligible window with a SNP count within ±10% of the corresponding target count.
4. Export selected control coordinates, SNP-count tables, and histograms showing the target count and matching range.

Matching uses physical length and SNP count. Both biallelic and multiallelic SNPs qualify, with each genomic position counted once; indels and mixed SNP–indel records are excluded.

### Inputs and outputs

**Inputs:** Original HGDP chromosome VCF files named `hgdp_wgs.20190516.full.chr1.vcf.gz` through `hgdp_wgs.20190516.full.chr22.vcf.gz`. These must be available locally to run the workflow.

**Outputs:** Target SNP counts, selected control-region coordinates and counts, tables of all candidate windows, histograms in PNG/PDF/SVG formats, and run settings and provenance. Outputs are organized in dated folders under `MHC_control_regions/results/<target>/` by default.

See the [control-region README](MHC_control_regions/README.md) for target coordinates, detailed counting criteria, installation requirements, commands, and output filenames.
