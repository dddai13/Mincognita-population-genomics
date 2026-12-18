
ID=$1
bedtools coverage \
    -a ${ID}.bed \
    -b ${ID}.depth2x.regions.bed \
    > ${ID}.genes.depth2x_overlap.tsv

awk 'BEGIN{OFS="\t"} $NF>=0.5 {
    print $1,$2,$3,$4
}' ${ID}.genes.depth2x_overlap.tsv \
    > ${ID}.collesped.gene
