#! /bin/bash -l

for i in /path_to/ddd/Mi_populations/*bam;do
singularity exec --bind /beegfs --nv /path_to/ddd/tools/GPU/4.0.1-1.sif pbrun deepvariant --gvcf \
 --pb-model-file /path_to/ddd/tools/GPU/deepvariant_extra_model_files_v4.0.1-1/A6000/deepvariant.eng \
  --ref /path_to/ddd/tools/GPU/Mi.v2.fasta \
 --in-bam $i  --out-variants ${i/.bam/.va.g.vcf}

done
