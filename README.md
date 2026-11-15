# Clock_Simulated_Microgravity

This is a repository for scripts used in the manuscript "Simulated Microgravity Disrupts Circadian Regulation in *Arabidopsis thaliana*".

Scripts:

- trimming.sh: To trim ends of fasta files during data processing.
- downsample.sh: To downsample all samples with reads over 130M.
- salmon.sh: To map reads to AtRTD3 with Salmon.
- tpm_filtering.R: Script for filtering low-expressed reads in the dataset as described in the manuscript.
- DESeq2_Normalization.R: Script for normalizing raw counts.
- MetaCycle.R: Script for analysis of rhythmicity in normalized counts.
- Kmeans_Clustering.R: Script for K-means clustering.
- Luciferase_data_normalization.R: Script for importing and normalizing Luciferase imaging data obtained from FIJI.


