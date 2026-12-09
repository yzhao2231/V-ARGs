# Mining-derived vanadium co-selects high-risk antibiotic resistomes along the soil–plant continuum

## Overview

This repository contains custom R scripts for the analyses of vanadium-induced antibiotic resistance co-selection and microbial and resistome connectivity across the bulk soil–rhizosphere–endophyte–phyllosphere continuum.

## Code inventory

| R script | Analysis | Figure |
| --- | --- | --- |
| `01. NMDS_ordiSurf_V_PERMANOVA.R` | NMDS ordination, vanadium-gradient surface fitting, and PERMANOVA of soil resistomes. | Fig. 3a–b |
| `02. ABT_analysis_abiotic_predictors_ARGs.R` | Aggregated boosted tree (ABT) analysis of the relative importance of abiotic predictors of resistome variation. | Fig. 3c–d |
| `03. pRDA_V_high_risk_resistome.R` | Partial redundancy analysis of the independent contribution of vanadium to high-risk resistome variation. | Fig. 3e |
| `04. V_ARG_path_analysis.R` | Path analysis of vanadium, mobile genetic elements (MGEs), and high-risk resistomes. | Fig. 3f |
| `05a. FEAST_pathway_specific_microbial_contribution.R` | Pathway-specific microbial source tracking across matched soil–plant systems. | Fig. 4a |
| `05b. FEAST_source_track_soil_plant_micro_connectivity.R` | FEAST-based estimation of microbial contributions from 14 soil sources to plant microbiomes. | Fig. 4c–e |
| `06. V_belowground_microbial_connectivity.R` | Associations between soil vanadium concentrations and bulk soil–rhizosphere microbial similarity. | Fig. 4b |
| `07. V_soil_plant_microbial connectivity.R` | Associations between soil vanadium concentrations and soil-derived microbial contributions to plants. | Fig. 4c |
| `08. microbial_connectivity_vs_resistome_MCI.R` | Relationships between microbial source contributions and soil–plant resistome connectivity using the matched connectivity index (MCI). | Fig. 4d |
| `09. Microbial_source_weighted_prediction_for_resistome_connectivity.R` | Microbial source-weighted prediction of plant resistome profiles and assessment of predicted–observed similarity. | Fig. 4e |
| `10. High_risk_ARG_LMM.R` | Linear mixed-effects modeling of vanadium concentration and exposure duration effects on high-risk ARG abundance. | Fig. 5b |