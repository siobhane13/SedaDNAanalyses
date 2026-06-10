#!/bin/bash
set -euo pipefail

if [ "$#" -lt 2 ]; then
    echo "Usage: bash submit_megan_extract.sh <rma_dir> <taxa.txt>"
    exit 1
fi

rma_dir="$1"
taxa_file="$2"

outdir="${rma_dir}/extracted_reads"
slurm_dir="${rma_dir}/slurm_extract_logs"

mkdir -p "$outdir" "$slurm_dir"

# -----------------------------
# 1. Validate taxa file
# -----------------------------
if [ ! -s "$taxa_file" ]; then
    echo "ERROR: Taxa file missing or empty: $taxa_file" >&2
    exit 10
fi

# -----------------------------
# 2. Validate RMA directory
# -----------------------------
shopt -s nullglob
rma_files=("$rma_dir"/*.rma6)
if [ ${#rma_files[@]} -eq 0 ]; then
    echo "ERROR: No .rma6 files found in directory: $rma_dir" >&2
    exit 11
fi

# -----------------------------
# 4. Check sbatch availability
# -----------------------------
if ! command -v sbatch >/dev/null 2>&1; then
    echo "ERROR: sbatch command not found in PATH" >&2
    exit 12
fi

# -----------------------------
# Loop through RMA files + taxa
# -----------------------------
for rma in "${rma_files[@]}"; do

    while read -r taxon; do
        [ -z "$taxon" ] && continue

        safe_taxon=$(echo "$taxon" | tr ' ' '_')

        jobname=$(basename "$rma" .rma6)_${safe_taxon}

        # Submit job
        if ! sbatch \
            -J extract_${safe_taxon} \
            -o "${slurm_dir}/${jobname}.out" \
            --cpus-per-task=1 \
            --mem=8G \
            --time=02:00:00 \
            /hpcfs/users/a1739987/script/run_meganReadExtract.sh \
                "$rma" \
                "$taxon" \
                "$outdir"
        then
            echo "ERROR: Failed to submit job for $rma (taxon: $taxon)" >&2
            continue
        fi

    done < "$taxa_file"

done
