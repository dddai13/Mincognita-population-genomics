ID=$1
mosdepth \
    --threads 20 \
    --no-per-base \
    --by 1000 \
    --mapq 20 \
    --flag 3844 \
    ${ID}.win1k \
    ${ID}.markdup.bam
