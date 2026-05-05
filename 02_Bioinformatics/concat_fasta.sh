#!/bin/bash
#SBATCH -p icelake
#SBATCH -c 1
#SBATCH --time=24:00:00
#SBATCH --mem=4GB
#SBATCH --output=concat_fasta_%j.log

BASE="/hpcfs/groups/acad_users/Refs/aus_mammals/output"

> aus_mammals.fasta

########################################
# 1. Process species directories
########################################
for d in "$BASE"/*; do
    [ -d "$d" ] || continue

    masked=$(find "$d" -type f -name "*.fna_masked.fna.gz" | head -n 1)

    if [[ -n "$masked" ]]; then
        echo "Using masked: $masked"
        zcat "$masked" >> aus_mammals.fasta
    else
        normal=$(find "$d" -type f \
            \( -name "*.fa.gz" -o -name "*.fasta.gz" -o -name "*.fna.gz" \) \
            ! -name "*masked*" | head -n 1)

        if [[ -n "$normal" ]]; then
            echo "Using normal: $normal"
            zcat "$normal" >> aus_mammals.fasta
        else
            echo "WARNING: no fasta in $d" >&2
        fi
    fi
done

########################################
# 2. Process top-level FASTA files
########################################

# First include masked ones (if any)
find "$BASE" -maxdepth 1 -type f -name "*.fna_masked.fna.gz" | sort | while read f; do
    echo "Using top-level masked: $f"
    zcat "$f" >> aus_mammals.fasta
done

# Then include non-masked ones that don't have a masked counterpart
find "$BASE" -maxdepth 1 -type f \
    \( -name "*.fa.gz" -o -name "*.fasta.gz" -o -name "*.fna.gz" \) \
    ! -name "*masked*" | sort | while read f; do

    # check if a masked version exists
    masked_version="${f%.gz}_masked.fna.gz"

    if [[ -f "$masked_version" ]]; then
        echo "Skipping $f (masked version exists)"
    else
        echo "Using top-level normal: $f"
        zcat "$f" >> aus_mammals.fasta
    fi
done
