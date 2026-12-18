#! /bin/bash -l

for R1 in /path_to/ddd/Mi_populations/*_R1.fq.gz;do
ID=$(basename $R1 |sed 's/_R1.fq.gz//')


singularity exec --bind /beegfs --nv /path_to/ddd/tools/GPU/4.0.1-1.sif \
  pbrun fq2bam \
  --ref /path_to/ddd/tools/GPU/Mi.v2.fasta \
  --in-fq ${ID}_R1.fq.gz ${ID}_R2.fq.gz "@RG\tID:$ID\tPL:ILLUMINA\tPU:PU\tLB:lib4\tSM:$ID" \
  --out-bam ${ID}.bam

done
