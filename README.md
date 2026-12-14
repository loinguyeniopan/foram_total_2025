# Benthic foraminifera of offshore platforms

R code and analysis inputs for the manuscript *Monothalamous foraminifera are useful bioindicators for DNA-based benthic monitoring of North Sea offshore platforms*.

## Associated publication

Nguyen, N.-L., Frontalini, F., Bouchet, V. M. P., Cermakova, K., Merzi, T., & Pawłowski, J. (2026). *Monothalamous foraminifera are useful bioindicators for DNA-based benthic monitoring of North Sea offshore platforms*. **Marine Environmental Research, 213**, 107608. [https://doi.org/10.1016/j.marenvres.2025.107608](https://doi.org/10.1016/j.marenvres.2025.107608)

Raw 18S rRNA 37F-41F amplicon sequences are available from NCBI SRA BioProject [PRJNA1291696](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1291696).

## Analysis scripts

Scripts are in `analysis-plotting/` and should be run in numerical order.

- `00_dna_filter.R` filters representative sequences and ASVs, and creates the final ASV table and FASTA file.
- `01_taxonomic_composition.R` summarizes taxonomic composition and produces read- and ASV-based bar plots.
- `02_alpha_beta_diversity.R` calculates alpha diversity and CSS-normalized Bray-Curtis NMDS.
- `03_fgAMBI_18_21.R` derives ecological groups from the 2018 environmental gradient and calculates fgAMBI for both sampling years.
- `04_indicators.R` defines impact groups from the contamination gradient and performs indicator-ASV analysis.

## Requirements

Scripts use R with `tidyverse`, `Biostrings`, `vegan`, `metagenomeSeq`, `ggplot2`, `ggrepel`, `FactoMineR`, `factoextra`, `Hmisc`, `reshape2`, `labdsv`, and `pheatmap`. Record `sessionInfo()` when reproducing an analysis so that package versions are retained with the results.

## Analysis notes

Technical replicates are collapsed for alpha-diversity calculations. The ecological-group thresholds in `03_fgAMBI_18_21.R` are trained on the 2018 environmental gradient and then applied to both years. The indicator analysis aligns its impact groups explicitly to the community matrix before calculation.
