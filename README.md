# ECCS-DT: Dataset Curation Scripts

This repository contains scripts used to curate the datasets for the passive permeability QSAR model incorporated into ECCS-DT (Extended Clearance Classification System Decision Tree). It accompanies the manuscript **The Way Out: Implementation of an ECCS-based tool for predicting xenobiotic major elimination pathways** by Enrique Llobet-Serra, Rita Ortega-Vallbona, Jessica Coto Palacio, Susana Proença, Domenico Gadaleta, Rafael Gozalbes, Eva Serrano-Candelas. Paper in preparation.

The repository documents the dataset curation stage of the workflow. The ECCS-DT tool is available at [ChemoPredictionSuite](https://chemopredictionsuite.com/ECCS-DTpredictions).

## Contents

- [Overview](#overview)
- [Files and usage](#files-and-usage)
- [Dependencies](#dependencies)
- [Scope and availability](#scope-and-availability)
- [Reference](#reference)
- [Licence](#licence)

## Overview

ECCS-DT assigns compounds to Extended Clearance Classification System classes using molecular weight, ionisation state at physiological pH and passive permeability. When a passive permeability value is not provided, the web tool can estimate it using a QSAR model.

The scripts in this repository were used to prepare the datasets for development and evaluation of that QSAR model. They are provided to document the curation procedures reported in the manuscript and to support inspection of the resulting datasets.

## Files and usage

The scripts are run in numerical order from the `Curation_scripts/` directory. They process the Esaki 2024 and Varma 2012 MDCKII-LE datasets.

| Script | Input | Processing and output |
| --- | --- | --- |
| `step1_Protonation.py` | Each dataset’s `_retrievedSMILES.csv` file | Uses Dimorphite-DL to generate a protonated SMILES at pH 7.4 from `Retrieved_SMILES`. Adds the protonated SMILES columns and writes a `-preprocessed.csv` file for each dataset. |
| `step2_cleaning_and_sanizitation.py` | Each dataset’s `-preprocessed.csv` file | Assigns a permeability class using a threshold of 5 for `Original_VALUE`; sanitises SMILES, removes salts and compounds outside the permitted atom set, resolves duplicate structures and separates mixtures. Writes a curated `.csv` file for each dataset and, where applicable, files for manual review. |
| `step3_combinedatasets.py` | The two curated dataset `.csv` files | Merges records by SMILES, compares permeability classes for compounds present in both datasets and excludes conflicting classifications from the final dataset. Writes the merged analysis, final dataset and comparison figure to `data/results_merge/`. |

The `_retrievedSMILES.csv` files are the starting inputs for these scripts. 
[DESCRIBE HERE the preceding extraction of data from the publications and retrieval of SMILES from compound names]
## Dependencies

The dataset curation scripts were run with Python 3.13 and the following packages:

| Package | Version |
| --- | --- |
| Dimorphite-DL | 2.0.2 |
| RDKit | 2025.09.6 |
| pandas | 2.3 |
| NumPy | 2.4 |
| SciPy | 1.17 |
| Seaborn | 0.13 |
| Matplotlib | 3.10 |

## Scope and availability

This repository contains the dataset curation scripts the input datasets with retrieved SMILES, the intermediate datasets and the curated outputs used to develop the passive permeability QSAR model. The steps used to retrieve SMILES from compound names is not included and will be documented separately in the corresponding file's directory.

ProtoQSAR’s proprietary descriptor calculation, feature selection and model development code is not included. The modelling methods and selected descriptors are reported in the accompanying manuscript.

## Reference

If you use these materials, please cite:

Llobet-Serra E., Ortega-Vallbona R., Coto Palacio J., Proença S., Gadaleta D., Gozalbes R., Serrano-Candelas E. The Way Out: Implementation of an ECCS-based Tool for Predicting Xenobiotic Major Elimination Pathways. Manuscript under review.

## Licence

**[Insert the applicable licence and link to the `LICENSE` file, if one is included. Do not retain this section as an MIT licence statement unless that licence has been approved for these scripts.]**
