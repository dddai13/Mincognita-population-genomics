
plink --vcf GWAS.final.vcf.gz --double-id --allow-extra-chr --vcf-half-call m --make-bed --out Mi_GWAS
awk 'NR==FNR{a[$2]=$0; next} ($2 in a){print a[$2]}' MiAll.PCA.eigenvec Mi_GWAS.fam > GWAS.eigenvec
awk '{print $3,$4,$5,$6,$7}' GWAS.eigenvec > covariates.txt
gemma -bfile Mi_GWAS -p phenotype.zscore.txt -gk 1 -o kinship
