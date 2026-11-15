library(DESeq2)

# Load raw counts:
salmon_counts <- read.csv("KSC_salmon_filtered_from_tpm.csv", row.names = 1)

# Load in conditions:
conditions <- read.csv("RData/timecourse_conditions.csv")

# make dds object
dds <- DESeqDataSetFromMatrix(countData = round(salmon_counts), 
                              colData = conditions,
                              design = ~ Time + Condition + Time:Condition)

# Run DESeq on data: 
KSC_dds <- DESeq(dds)
