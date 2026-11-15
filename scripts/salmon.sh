module load salmon

salmon quant -i /Index -l A -1 sampleID_R1_clean.fq -2 sampleID_R2_clean.fq --validateMappings -o sampleID.quant