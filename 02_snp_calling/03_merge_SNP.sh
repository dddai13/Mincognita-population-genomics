singularity exec /path_to/ddd/tools/GPU/glnexus.v1.2.7.sif \
    glnexus_cli --config DeepVariantWGS *va.g.vcf \
    | bcftools view -Oz -o All_samples.vcf.gz - \
    && bcftools index -t All_samples.vcf.gz
