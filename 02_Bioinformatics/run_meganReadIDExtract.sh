#!/bin/bash
set -euo pipefail

module load Singularity

CONTAINER=/hpcfs/groups/acad_users/containers/megan_6.24.20--h9ee0642_0.sif

rma_file="$1"
taxon="$2"
outdir="$3"

# -----------------------------
# 1. Validate inputs
# -----------------------------
if [ ! -f "$rma_file" ]; then
    echo "ERROR: RMA file not found: $rma_file" >&2
    exit 2
fi

if [ -z "$taxon" ]; then
    echo "ERROR: Taxon name is empty" >&2
    exit 3
fi

if [ ! -d "$outdir" ]; then
    echo "ERROR: Output directory does not exist: $outdir" >&2
    exit 4
fi

if [ ! -f "$CONTAINER" ]; then
    echo "ERROR: Singularity container not found: $CONTAINER" >&2
    exit 5
fi

# -----------------------------
# 5. Cleanup on failure
# -----------------------------
base=$(basename "$rma_file" .rma6)

# FIX: safe taxon for filenames
safe_taxon=$(echo "$taxon" | tr ' ' '_')
outfile="${outdir}/${base}_${safe_taxon}.fasta"

trap 'rm -f "$outfile"' ERR

# -----------------------------
# Run MEGAN read-extractor
# -----------------------------
singularity exec -B /hpcfs/ "$CONTAINER" \
    read-extractor \
    -i "$rma_file" \
    -o "$outfile" \
    -c Taxonomy \
    -n "$taxon" \
    -b

# -----------------------------
# 4. Warn if output is empty
# -----------------------------
if [ ! -s "$outfile" ]; then
    echo "WARNING: Output FASTA is empty for taxon '$taxon' in file '$rma_file'" >&2
fi
