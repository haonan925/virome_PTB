# Longitudinal dynamics of the maternal gut virome associates with metabolic features of preterm birth

This repository contains the R and Python source code for the computational analysis and visualization presented in our study on the temporal dynamics of the maternal gut virome and its multi-omic interactions during pregnancy.

## Project Overview
This study characterizes the longitudinal changes in the maternal gut virome and integrates these findings with bacteriome, metabolome, and host immune (blood cell) data to identify signatures associated with Preterm Birth (PTB).

## Repository Structure
The scripts are organized and numbered according to the logical flow of the analysis. For full reproduction, please execute them in numerical order.

### 1. Core Computational Analysis
* **`1_characteristic.R`**: Profiles the characteristics of the maternal gut virome and clinical cohort.
* **`2_virus_diff.R`**: Analyzes viral diversity, temporal dynamics, and specific associations with PTB and its subtypes.
* **`3_virus_bact_interplay.R`**: Investigates the complex longitudinal interactions between the maternal gut virome and bacteriome.
* **`3_virus_bact_mediation.R`**: Performs mediation analysis to explore causal pathways between the maternal gut virome, bacteriome, and PTB status.
* **`4_virus_bact_metab.R`**: Integrates virome and bacteriome data with the maternal metabolome to identify functional multi-omic signatures.
* **`5_omic_bloodcell.R`**: Bridges the multi-omic signatures with host systemic immune profiles to identify the microbial-metabolic-immune axis in PTB.

### 2. Predictive Modeling
* **`6_predict_preterm.R` & `6_predict_wk_to_delivery2.R` & `6_predict_wk.R`**: Machine learning pipeline for classifying PTB, and predicting time-to-delivery and gestational age.

### 3. Visualization Scripts
* **`plot_fig1.R` to `plot_fig6.R`**: Scripts for synthesizing analytical outputs into all main and supplementary figures. 
* **`plot_fig2e.ipynb`**: Python-based notebook for specialized circular visualizations.

### 4. Utilities
* **`help_func.R`**: Central utility script containing helper functions for data cleaning, statistical transformations, and visualization configurations used across the project.

## Data Availability
The raw virome metagenomic and 16S rRNA sequencing data generated in this study have been deposited in the National Genomics Data Center (NGDC, https://ngdc.cncb.ac.cn/) under accession numbers CRA036881 and CRA014766, respectively. The raw metabolomics data, clinical metadata, and preprocessed virome and 16S rRNA-derived bacterial datasets are available in the NGDC under accession number OMIX018659. Source data underlying the figures are provided in the Supplementary Data files.
