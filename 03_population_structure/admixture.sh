#! /bin/bash -l 
#SBATCH -J admixture 
#SBATCH -e out.erri 
#SBATCH -o Test-Job-%j.output 
#SBATCH --mail-type=END 
#SBATCH --mail-user=dddai@ucdavis.edu 
#SBATCH --partition=low
#SBATCH --time=1-12:00:00 
#SBATCH --account=ctbrowngrp 
#SBATCH --cpus-per-task=30 

bcftools view -m2 -M2 -v snps 369.g.filter2.vcf.gz -Oz -o 369.biallelic.snp.vcf.gz
bcftools index 369.biallelic.snp.vcf.gz

plink --vcf 369.biallelic.snp.vcf.gz \
      --double-id \
      --allow-extra-chr \
      --make-bed \
      --out Mi.admixture

plink --bfile Mi.admixture \
      --geno 0.05 \
      --maf 0.05 \
      --indep-pairwise 50 10 0.1 \
      --allow-extra-chr \
      --out Mi.prune

plink --bfile Mi.admixture \
      --extract Mi.prune.prune.in \
      --make-bed \
      --allow-extra-chr \
      --out Mi.admixture.pruned

awk '{$1=1; print}' Mi.admixture.pruned.bim > tmp
mv tmp Mi.admixture.pruned.bim

for K in {1..10}
do
  admixture --cv Mi.admixture.pruned.bed $K | tee log${K}.out
done

grep -h CV log*.out
