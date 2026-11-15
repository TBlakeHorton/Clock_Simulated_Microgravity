# Load in Packages:
library(tximport)
library(tidyverse)


# mport TPM:
tpm <- read.csv("tpm.csv", row.names = 1)

# Add gene column instead of rows for now:
tpm <- tpm%>%
  rownames_to_column(var = "gene")

# Check dimensions before removing spikes: 
dim(tpm) # 40,314 x 47

# remove ERCC spike-ins
tpm <- tpm[!grepl("^ERCC", tpm$gene),]
dim(tpm) #40222 x 47

# remove SIRV spike-ins
tpm <- tpm[!grepl("^SIRV", tpm$gene),]
dim(tpm) #40215 x 47

# Set rownames back to genes:
rownames(tpm) <- NULL
tpm <- tpm %>%
  column_to_rownames(var = "gene")

# get a list of every TPM value:
tpm_all <- data.frame(TPM = as.vector(as.matrix(tpm)))

# Load conditions dataset:
Conditions <- read.csv("RData/timecourse_conditions_full.csv")

#### Plots ####

# Make a histogram for the tpms to look at frequency of TPMs at the lower end:

ggplot(tpm_all, aes(x = TPM)) +
  geom_histogram(binwidth = 1, fill = "grey", color = "black") +
  theme_minimal() +
  labs(x = "TPM",
       y = "Frequency") +
  coord_cartesian(xlim = c(0, 10))


#### Separate by condition to compare frequency ####

tpm_ctrl <- tpm %>%
  dplyr::select(starts_with("ctrl"))

tpm_rpm <- tpm %>%
  dplyr::select(starts_with("rpm"))

# Split by Rep:

tpm_ctrl_rep1 <- tpm_ctrl %>%
  dplyr::select(ends_with("rep1"))
tpm_ctrl_rep2 <- tpm_ctrl %>%
  dplyr::select(ends_with("rep2"))

tpm_rpm_rep1 <- tpm_rpm %>%
  dplyr::select(ends_with("rep1"))
tpm_rpm_rep2 <- tpm_rpm %>%
  dplyr::select(ends_with("rep2"))


# Now, lets look at rep 1 for control and rpm:

# Form list of all TPM values for rep 1 ctrl and rpm:
tpm_ctrl_rep1_all <- data.frame(TPM = as.vector(as.matrix(tpm_ctrl_rep1)))
tpm_rpm_rep1_all <- data.frame(TPM = as.vector(as.matrix(tpm_rpm_rep1)))

# Form list of all TPM values for rep 2:
tpm_ctrl_rep2_all <- data.frame(TPM = as.vector(as.matrix(tpm_ctrl_rep2)))
tpm_rpm_rep2_all <- data.frame(TPM = as.vector(as.matrix(tpm_rpm_rep2)))

ctrl_tpms <- 
  ggplot(tpm_ctrl_rep1_all, aes(x = TPM)) +
  geom_histogram(binwidth = 0.5, fill = "grey", color = "black") +
  theme_minimal() +
  coord_cartesian(xlim = c(0, 10),
                  ylim = c(0, 100000)) +
  geom_vline(xintercept = 1, linewidth = 1.5, linetype = "dashed") +
  scale_x_continuous(breaks = 1:10) +
  labs(x = "TPM (Ctrl Rep 1)",
       y = "Frequency") +
  theme(text = element_text(size = 20))
ctrl_tpms

ctrl_tpm_2 <- 
  ggplot(tpm_ctrl_rep2_all, aes(x = TPM)) +
  geom_histogram(binwidth = 0.5, fill = "grey", color = "black") +
  theme_minimal() +
  labs(x = "TPM (Ctrl Rep 2)",
       y = "Frequency") +
  coord_cartesian(xlim = c(0, 10),
                  ylim = c(0, 100000)) +
  geom_vline(xintercept = 1, linewidth = 1.5, linetype = "dashed") +
  scale_x_continuous(breaks = 1:10) +
  theme(text = element_text(size = 20))
ctrl_tpm_2

rpm_tpms <- 
  ggplot(tpm_rpm_rep1_all, aes(x = TPM)) +
  geom_histogram(binwidth = 0.5, fill = "grey", color = "black") +
  theme_minimal() +
  labs(x = "TPM (RPM Rep 1)",
       y = "Frequency") +
  coord_cartesian(xlim = c(0, 10),
                  ylim = c(0, 100000)) +
  geom_vline(xintercept = 1, linewidth = 1.5, linetype = "dashed") +
  scale_x_continuous(breaks = 1:10) +
  theme(text = element_text(size = 20))
rpm_tpms

rpm_tpm_2 <- 
  ggplot(tpm_rpm_rep2_all, aes(x = TPM)) +
  geom_histogram(binwidth = 0.5, fill = "grey", color = "black") +
  theme_minimal() +
  labs(x = "TPM (RPM Rep 2)",
       y = "Frequency") +
  coord_cartesian(xlim = c(0, 10),
                  ylim = c(0, 100000)) +
  geom_vline(xintercept = 1, linewidth = 1.5, linetype = "dashed") +
  scale_x_continuous(breaks = 1:10) +
  theme(text = element_text(size = 20))
rpm_tpm_2

#### Assign cutoff for TPM > 1 in either replicate in at least one timepoint:####
keep_genes <- apply(tpm, 1, function(gene_tpm) { 
  df <- data.frame(
    TPM = gene_tpm,
    timepoint = Conditions$Time,
    replicate = Conditions$Replicate,
    condition = Conditions$Condition  # Make sure this column exists
  )
  
  # For each timepoint
  any(sapply(unique(df$timepoint), function(tp) {
    # Subset to current timepoint
    sub_df <- df[df$timepoint == tp, ]
    
    # Check each condition separately
    any(sapply(unique(sub_df$condition), function(cond) {
      cond_df <- sub_df[sub_df$condition == cond, ]
      
      # Require both replicates in that condition to have TPM > 1
      sum(cond_df$TPM > 1) == 2
    }))
  }))
})

# Filter TPM matrix
filtered_tpm <- tpm[keep_genes, ]
genes_to_keep <- rownames(filtered_tpm)

# Now lets load in our raw counts from Salmon:
salmon_counts <- read.csv("RData/Salmon/raw_counts.csv", row.names = 1)

# Filter the counts based on TPM filtering:
filtered_salmon_counts <- salmon_counts[genes_to_keep, ]

# Save filtered_salmon_counts:
write.csv(filtered_salmon_counts, "RData/Salmon/KSC_salmon_filtered_from_tpm.csv", row.names = TRUE)
