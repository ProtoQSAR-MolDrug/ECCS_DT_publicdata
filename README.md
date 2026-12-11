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

| File or directory | Description |
| --- | --- |
| `[script_1.py]` | [Describe its input, principal curation steps and output.] |
| `[script_2.py]` | [Describe its input, principal curation steps and output.] |
| `[data/]` | [Describe the datasets included here, if any.] |
| `[results/]` | [Describe curated outputs included here, if any.] |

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

This repository contains the dataset curation scripts **[and any datasets or outputs actually deposited]**. ProtoQSAR’s proprietary descriptor calculation, feature selection and model development code is not included. The modelling methods and selected descriptors are reported in the accompanying manuscript.

## Reference

If you use these materials, please cite:

Llobet-Serra E., Ortega-Vallbona R., Coto Palacio J., Proença S., Gadaleta D., Gozalbes R., Serrano-Candelas E. The Way Out: Implementation of an ECCS-based Tool for Predicting Xenobiotic Major Elimination Pathways. Manuscript under review.

Repository: **[insert permanent repository URL or archived DOI when available]**

## Licence

**[Insert the applicable licence and link to the `LICENSE` file, if one is included. Do not retain this section as an MIT licence statement unless that licence has been approved for these scripts.]**
