#!/usr/bin/env bash
set -euo pipefail

export OPENBLAS_NUM_THREADS=1
export OPENBLAS_DEFAULT_NUM_THREADS=1
export OMP_NUM_THREADS=1

ref=Mi.v2.fasta
list=gvcfs.parallel.qc.list
populations=all_isolates.tsv
outdir="$PWD/pixy_out"
chromosome_list="${1:-${ref}.fai}"

cpu_budget="${SLURM_CPUS_PER_TASK:-256}"
pixy_cores="${PIXY_CORES:-30}"
chrom_jobs="${CHROM_JOBS:-4}"

if (( pixy_cores >= cpu_budget )); then
    pixy_cores=$((cpu_budget > 1 ? cpu_budget - 1 : 1))
fi
max_jobs=$((cpu_budget / (pixy_cores + 1)))
if (( max_jobs < 1 )); then max_jobs=1; fi
if (( chrom_jobs > max_jobs )); then chrom_jobs=$max_jobs; fi

[[ -s "$chromosome_list" && -s "$populations" ]] || {
    printf '缺少染色体清单或样本分组文件。\n' >&2
    exit 1
}

mkdir -p "$outdir/logs" "$outdir/work"

mapfile -t chromosomes < <(
    awk '$1 ~ /^Mi_Chr_[0-9]+$/ && !seen[$1]++ {print $1}' "$chromosome_list"
)
(( ${#chromosomes[@]} > 0 )) || {
    printf '没有找到 Mi_Chr_* 染色体。\n' >&2
    exit 1
}

run_chromosome() {
    local chr="$1"
    local vcf="${chr}.allsites.qc.vcf.gz"
    local prefix="${chr}.all_isolates"
    local result="$outdir/${prefix}_pi.txt"
    local workdir="$outdir/work/$chr"
    local records

    if [[ -s "$result" ]]; then
        printf '复用已完成结果 %s\n' "$chr"
        return
    fi

    mkdir -p "$workdir"
    printf '开始 %s，日志位于 %s/logs/%s.log\n' "$chr" "$outdir" "$chr"
    exec > "$outdir/logs/${chr}.log" 2>&1

    if [[ -s "$vcf" ]] && ! bcftools index -n "$vcf" >/dev/null 2>&1; then
        bcftools index -f "$vcf" || printf '无法给现有 VCF 建索引，将检查是否需要重建。\n'
    fi

    records=$(bcftools index -n "$vcf" 2>/dev/null) || records=0

    if [[ "$records" =~ ^[1-9][0-9]*$ ]]; then
        printf '复用 %s，包含 %s 条记录\n' "$vcf" "$records"
    else
        printf '重建 %s\n' "$vcf"
        bcftools merge --gvcf "$ref" \
            --file-list "$list" -r "$chr" -Ou |
        bcftools convert --gvcf2vcf --fasta-ref "$ref" -Ou |
        bcftools view -a --threads 4 -Oz -o "$workdir/$vcf"

        bcftools index -f "$workdir/$vcf"
        mv "$workdir/$vcf" "$vcf"
        mv "$workdir/$vcf.csi" "$vcf.csi"
    fi

    pixy --stats pi \
        --vcf "$vcf" \
        --populations "$populations" \
        --window_size 100000 \
        --include_multiallelic_snps \
        --n_cores "$pixy_cores" \
        --output_folder "$workdir" \
        --output_prefix "$prefix"

    mv "$workdir/${prefix}_pi.txt" "$result"
}

export ref list populations outdir pixy_cores
export -f run_chromosome

printf '共 %s 条染色体，并行任务数 %s，每任务 %s 核\n' \
    "${#chromosomes[@]}" "$chrom_jobs" "$pixy_cores"

printf '%s\0' "${chromosomes[@]}" |
    xargs -0 -n 1 -P "$chrom_jobs" \
    bash -e -o pipefail -c 'run_chromosome "$1"' _

pi_files=()
for chr in "${chromosomes[@]}"; do
    pi_files+=("$outdir/${chr}.all_isolates_pi.txt")
done

awk -F '\t' '
    FNR == 1 {
        d = c = 0
        for (i = 1; i <= NF; i++) {
            if ($i == "count_diffs") d = i
            if ($i == "count_comparisons") c = i
        }
        if (!d || !c) {
            print "缺少汇总列：" FILENAME > "/dev/stderr"
            bad = 1
            exit 1
        }
        next
    }
    $c > 0 {
        diffs += $d
        comparisons += $c
    }
    END {
        if (bad || comparisons == 0) exit 1
        print "count_diffs\tcount_comparisons\tchromosome_only_pi"
        printf "%.0f\t%.0f\t%.8g\n", diffs, comparisons, diffs / comparisons
    }
' "${pi_files[@]}" > "$outdir/chromosome_only_pi.tsv"

cat "$outdir/chromosome_only_pi.tsv"
