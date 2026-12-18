set -euo pipefail
ID=$1

bwa index ${ID}.genome.fasta

bwa mem -t 60 ${ID}.genome.fasta \
    ${ID}_R1.fq.gz ${ID}_R2.fq.gz \
    | samtools sort -n -@ 16 -o ${ID}.name.bam -

samtools fixmate -@ 16 -m \
    ${ID}.name.bam ${ID}.fixmate.bam

samtools sort -@ 16 \
    -o ${ID}.sorted.bam ${ID}.fixmate.bam

samtools markdup -@ 16 \
    ${ID}.sorted.bam ${ID}.markdup.bam

samtools index ${ID}.markdup.bam
