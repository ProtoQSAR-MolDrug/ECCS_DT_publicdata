# Esaki 2024 dataset

The starting data were obtained from the supplementary material accompanying [Esaki et al. (2024)](https://doi.org/10.1186/s13321-024-00826-z). The source table contains compound identifiers, canonical SMILES, curated permeability values and units, cell-line labels, and a field indicating whether an entry was manually curated.

Entries were retained when `curated_cell_line` was `LE-MDCK2` or `RRCK` and `manually_curated` was `Manually Curated`. Applied to the source CSV examined for this repository, these criteria selected 530 records: 157 labelled `LE-MDCK2` and 373 labelled `RRCK`. All selected records reported permeability in `10^-6cm/s`. The selected data were subsequently processed by the dataset curation scripts described in the repository’s main README.