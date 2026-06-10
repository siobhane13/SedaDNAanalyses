#!/bin/bash

set -euo pipefail

if [ "$#" -lt 2 ]; then
    echo "Usage: bash submit_blast2rma6.sh <blast_results_dir> <fasta_dir>"
    exit 1
fi

blast_dir="$1"
fasta_dir="$2"

# -------------------------
# outputs
# -------------------------
rma_dir="${blast_dir}/rma"
log_dir="${blast_dir}/rma_logs"
slurm_dir="${blast_dir}/slurm_logs"

mkdir -p "$rma_dir" "$log_dir" "$slurm_dir"

# -------------------------
# loop over BLAST outputs
# -------------------------
for blast_file in "${blast_dir}"/*_blast.out
do
    [ -f "$blast_file" ] || continue

    fname=$(basename "$blast_file")
    base="${fname%_blast.out}"

    # -------------------------
    # file size (GB)
    # -------------------------
    size_gb=$(du -BG "$blast_file" | cut -f1 | tr -d 'G')

    # -------------------------
    # tiering (Optimised for MEGAN6 full sequence mapping)
    # -------------------------
    if [ "$size_gb" -le 1 ]; then
        mem=128G
        time=08:00:00
        cpus=4
        partition=icelake
        tier=low

    elif [ "$size_gb" -le 3 ]; then
        mem=256G
        time=24:00:00
        cpus=16
        partition=highmem
        tier=mid

    else
        mem=750G
        time=3-00:00:00
        cpus=16
        partition=highmem
        tier=high
    fi
    echo "Submitting: $base ($size_gb G → $tier)"

    sbatch \
        -p "$partition" \
        --cpus-per-task="$cpus" \
        --mem="$mem" \
        --time="$time" \
        -J rma_${tier}_${base} \
        -o "${slurm_dir}/rma_${tier}_${base}.out" \
        /hpcfs/users/a1739987/script/run_blast2rma6.sh \
            "$blast_file" \
            "$rma_dir" \
            "$log_dir" \
            "$base" \
            "$fasta_dir"

done
