ID=$1

D=33  #Replace with the D value you actually obtained in Step 5.

zcat ${ID}.win1k.regions.bed.gz \
    | awk -v d="$D" 'BEGIN{OFS="\t"}
        ($3-$2)==1000 && $4>=1.6*d && $4<=2.4*d {
            print $1,$2,$3
        }' \
    | bedtools sort -i stdin \
    | bedtools merge -i stdin \
    > ${ID}.depth2x.regions.bed

