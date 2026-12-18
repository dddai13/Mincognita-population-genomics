gemma \
  -bfile Saizuolin_GWAS \
  -k output/kinship.cXX.txt \
  -c covariates.PC1_5.txt \
  -p phenotype.zscore.txt \
  -lmm 4 \
  -o Saizuolin_LC50_GWAS

##Download the .assoc.txt file from the 'output' folder and use it as an input file for R CMplot to generate a Manhattan plot.
