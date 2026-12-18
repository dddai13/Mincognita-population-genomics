groups=(L1a L1b L2a L2b L2c L2d L2e L2f)

for ((i=0; i<${#groups[@]}; i++)); do
  for ((j=i+1; j<${#groups[@]}; j++)); do
    g1=${groups[$i]}
    g2=${groups[$j]}

    vcftools --gzvcf 338.biallelic.snp.vcf.gz \
      --weir-fst-pop ${g1}.txt \
      --weir-fst-pop ${g2}.txt \
      --out ${g1}_vs_${g2}
  done
done
