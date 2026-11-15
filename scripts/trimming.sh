module load BBMap

bbduk.sh in1="sampleID_R1.fastq.gz" \
		in2="sampleID_R2.fastq.gz" \
       out1="sampleID_R1_clean.fastq.gz" \
       out2="sampleID_R2_clean.fastq.gz" \
       ref="/BBMap/bbmap/resources/polyA.fa.gz,/BBMap/bbmap/resources/truseq.fa.gz" \
       ktrim=r k=23 mink=11 hdist=1 tpe tbo qtrim=r trimq=10 minlength=20 ftl=13