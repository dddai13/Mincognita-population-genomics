###Since only a limited number of populations—rather than all the sequenced populations—had their drug resistance measured, it is necessary to extract the samples for which LC50 data are available:

bcftools view \
  -S pheno_samples.txt \
  -Oz \
  -o LC50_200_samples.vcf.gz \
  merged_all_samples.vcf.gz

bcftools view \
  -m2 -M2 \
  -v snps \
  -i 'MAF>0.03 && F_MISSING<0.2' \
  -Oz \
  -o GWAS.final.vcf.gz \
  subset_200.vcf.gz
