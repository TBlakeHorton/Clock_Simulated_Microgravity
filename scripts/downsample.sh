module load seqtk

Frac="FRACTION NUMBER HERE"

seqtk sample -s100 $SampleID_clean.fq $Frac > $OUT/sampleID_downssampled.fq