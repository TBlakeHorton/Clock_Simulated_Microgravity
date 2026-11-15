library(tidyverse)
library(DESeq2)

# Load DESeq dataset:
dds <- readRDS("salmon_dds.rds")

# VST
vsd <- vst(dds, blind = FALSE)
mat <- assay(vsd)

# Filter for gene list of interest:
mat_filtered <- mat[rownames(mat) %in% gene_list, ]

#scale
mat_scaled <- t(scale(t(mat_filtered)))

# set seed:
set.seed(0x43)

# Perform K-means clustering:
km_cluster <- kmeans(mat_scaled, centers = 4, nstart = 50)
