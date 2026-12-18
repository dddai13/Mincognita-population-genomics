ID=$1
mosdepth \
    --threads 20 \
    --no-per-base \
    --by ${ID}.resolved_controls.bed \
    --mapq 20 \
    --flag 3844 \
    ${ID}.controls \
    ${ID}.markdup.bam
