library(MetaCycle)
library(tidyverse)

# Load DESeq2 counts:
dds <- readRDS("salmon_dds.rds")
normcounts <- DESeq2::counts(dds, normalized = TRUE)

## Separate Control and RPM:

#Ctrl:
normcounts_ctrl <- as.data.frame(normcounts) %>%
  dplyr::select(starts_with("ctrl"))
colnames(normcounts_ctrl)

#RPM:
normcounts_rpm <- as.data.frame(normcounts) %>%
  dplyr::select(starts_with("rpm"))
colnames(normcounts_rpm)

# get transcripts to column:
normcounts_ctrl <- rownames_to_column(normcounts_ctrl, var = "Transcript")
normcounts_rpm <- rownames_to_column(normcounts_rpm, var = "Transcript")

##Write to csv formats for MetaCycle:
write.csv(normcounts_ctrl, "output/MetaCycle/deseq_normcounts_ctrl.csv", row.names = FALSE)
write.csv(normcounts_rpm, "output/MetaCycle/deseq_normcounts_rpm.csv", row.names = FALSE)

####### fixing period to 24h for phase comparison:
#Ctrl:
meta2d("output/MetaCycle/deseq_normcounts_ctrl.csv", 
       outdir = "output/MetaCycle_output/DESeq/ctrl", 
       filestyle = "csv",
       timepoints = c(48, 48, 52, 52, 56, 56,
                      60, 60, 64, 64, 68, 68,
                      72, 72, 76, 76, 80, 80,
                      84, 84, 88, 88, 92, 92),
       minper = 24,
       maxper = 24, 
       cycMethod = c("JTK", "LS"),
       outputFile = TRUE)

#RPM
meta2d("output/MetaCycle/deseq_normcounts_rpm.csv", 
       outdir = "output/MetaCycle_output/DESeq/rpm", 
       filestyle = "csv",
       timepoints = c(48, 48, 52, 52, 56, 56,
                      60, 60, 64, 68, 68,
                      72, 72, 76, 76, 80, 80,
                      84, 88, 88, 92, 92),
       minper = 24,
       maxper = 24, 
       cycMethod = c("JTK", "LS"),
       outputFile = TRUE)


####### free period for period comparison:
#Ctrl:
meta2d("output/MetaCycle/deseq_normcounts_ctrl.csv", 
       outdir = "output/MetaCycle_output/DESeq/ctrl_freeper", 
       filestyle = "csv",
       timepoints = c(48, 48, 52, 52, 56, 56,
                      60, 60, 64, 64, 68, 68,
                      72, 72, 76, 76, 80, 80,
                      84, 84, 88, 88, 92, 92),
       cycMethod = c("JTK", "LS"),
       outputFile = TRUE)

#RPM
meta2d("output/MetaCycle/deseq_normcounts_rpm.csv", 
       outdir = "output/MetaCycle_output/DESeq/rpm_freeper", 
       filestyle = "csv",
       timepoints = c(48, 48, 52, 52, 56, 56,
                      60, 60, 64, 68, 68,
                      72, 72, 76, 76, 80, 80,
                      84, 88, 88, 92, 92),
       cycMethod = c("JTK", "LS"),
       outputFile = TRUE)
