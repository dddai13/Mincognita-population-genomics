#! /bin/bash -l
Species=$1
REF=${Species}-SCAR.fasta
OUTDIR=${Species}-SCAR
mkdir -p $OUTDIR

bwa index $REF

for sample in /path_to/ddd/Mi-population/Africa_data/data/*R1.fq.gz
do
    index=$(basename $sample |sed 's/.R1.fq.gz//')
    PREFIX=$(dirname $sample)
    BAM=$OUTDIR/${index}.sorted.bam
    DEPTH=$OUTDIR/${index}.depth.txt
    STATS=$OUTDIR/${index}.coverage_stats.txt

    echo "Processing $PREFIX ..."

    # 比对
    bwa mem -t 30 $REF ${PREFIX}/${index}.R1.fq.gz ${PREFIX}/${index}.R2.fq.gz | samtools view -@ 12 -Sb - | samtools sort -@ 12 -o $BAM
    samtools index $BAM

    # 获取覆盖度信息
    samtools depth -a $BAM > $DEPTH

    # 统计覆盖情况
    TOTAL_LEN=$(wc -l < $DEPTH)
    COV1=$(awk '$3>=1{c++} END{print c+0}' $DEPTH)
    COV5=$(awk '$3>=5{c++} END{print c+0}' $DEPTH)
    COV10=$(awk '$3>=10{c++} END{print c+0}' $DEPTH)

    echo -e "Sample\tLength\t>=1x\t>=5x\t>=10x\t%>=1x\t%>=5x\t%>=10x" > $STATS
    echo -e "$index\t$TOTAL_LEN\t$COV1\t$COV5\t$COV10\t\
$(awk -v a=$COV1 -v b=$TOTAL_LEN 'BEGIN{printf "%.2f", (a/b)*100}')\t\
$(awk -v a=$COV5 -v b=$TOTAL_LEN 'BEGIN{printf "%.2f", (a/b)*100}')\t\
$(awk -v a=$COV10 -v b=$TOTAL_LEN 'BEGIN{printf "%.2f", (a/b)*100}')" >> $STATS
    rm $BAM

done

