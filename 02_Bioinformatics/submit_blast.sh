#!/bin/bash

set -euo pipefail

in_dir="$1"

if [ -z "$in_dir" ]; then
    echo "Usage: bash submit_blast.sh <input_fasta_directory>"
    exit 1
fi

# -------------------------
# output structure
# -------------------------
base_out="${in_dir}/blast_results"

outdir="${base_out}/results"
logdir="${base_out}/logs"
slurmdir="${base_out}/slurm_logs"

mkdir -p "$outdir" "$logdir" "$slurmdir"

# -------------------------
# loop over FASTA-like files only
# -------------------------
for l in "${in_dir}"/*
do
    [ -f "$l" ] || continue

    fname=$(basename "$l")

    # -------------------------
    # accept FASTA-family formats (+ optional compression)
    # -------------------------
    if [[ ! "$fname" =~ \.(fa|fasta|fna|fn)(\.gz|\.bz2|\.xz)?$ ]]; then
        continue
    fi

    # -------------------------
    # clean sample name
    # -------------------------
    base="$fname"
    base="${base%.gz}"
    base="${base%.bz2}"
    base="${base%.xz}"
    base="${base%.fa}"
    base="${base%.fasta}"
    base="${base%.fna}"
    base="${base%.fn}"

    # one-size-fits-all config for this run
    mem=700G
    cpus=28
    time=3-00:00:00
    partition=highmem
    tier=all_highmem

    # -------------------------
    # submit job
    # -------------------------
    sbatch \
        -p "$partition" \
        --cpus-per-task="$cpus" \
        --mem="$mem" \
        --time="$time" \
        -J blast_${tier}_${base} \
        -o "${slurmdir}/blast_${tier}_${base}.out" \
        /hpcfs/users/a1739987/script/run_blast.sh \ 
            "$l" \
            "$outdir" \
            "$logdir" \
            "$base"
done
