#!/bin/bash
set -euo pipefail

module load seqtk

# Usage:
#   bash extract_sequences_from_original.sh <extract_dir> <original_dir> <output_dir>

extract_dir="$1"      # MEGAN-extracted FASTA files
original_dir="$2"     # Original FASTA files
outdir="$3"           # Output directory

mkdir -p "$outdir"

for f in "$extract_dir"/*.fasta; do
    # Skip completely empty files
    if [ ! -s "$f" ]; then
        echo "Skipping empty file: $f"
        continue
    fi

    base=$(basename "$f")

    # Extract sample prefix (everything before .aus_mammal...)
    sample=$(echo "$base" | cut -d'.' -f1)

    # Extract taxon name
    taxon=$(echo "$base" | sed 's/.*blast_//; s/.fasta$//')

    # Find the matching original FASTA
    original_fasta="${original_dir}/${sample}.aus_mammal_0.5_complexity.fasta"

    if [ ! -f "$original_fasta" ]; then
        echo "WARNING: Original FASTA not found for sample $sample"
        continue
    fi

    # Extract read IDs from MEGAN file
    ids_file=$(mktemp)
    grep "^>" "$f" | sed 's/^>//; s/ .*//' > "$ids_file"

    # Skip if no IDs found
    if [ ! -s "$ids_file" ]; then
        echo "No read IDs found for $base — skipping"
        rm "$ids_file"
        continue
    fi

    outfile="${outdir}/${base}"

    # Extract sequences
    seqtk subseq "$original_fasta" "$ids_file" > "$outfile"

    echo "Extracted sequences for $base → $outfile"

    rm "$ids_file"
done
