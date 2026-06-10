#!/bin/bash

set -euo pipefail

# -------------------------
# inputs
# -------------------------
blast_file="$1"
rma_dir="$2"
log_dir="$3"
base="$4"
fasta_dir="$5"

# -------------------------
# environment
# -------------------------
module load Singularity

CONTAINER=/hpcfs/groups/acad_users/containers/megan_6.24.20--h9ee0642_0.sif

# -------------------------
# parameters
# -------------------------
minPercentIdentity=80
topPercent=20.0
minSupportPercent=0.01
lcaCoveragePercent=80
threads=8

logfile="${log_dir}/${base}.blast2rma.log"

{
echo "======================================="
echo "blast2rma START"
echo "Input: $blast_file"
echo "Start time: $(date)"
echo "======================================="
} > "$logfile"

singularity exec -B /hpcfs/ "$CONTAINER" \
    blast2rma \
    -i "$blast_file" \
    -f BlastText \
    -bm BlastN \
    -r "${fasta_dir}/${base}.fasta" \
    --out "$rma_dir" \
    --useCompression \
    --readAssignmentMode readCount \
    --minSupportPercent "$minSupportPercent" \
    --minPercentIdentity "$minPercentIdentity" \
    --topPercent "$topPercent" \
    --lcaAlgorithm weighted \
    --lcaCoveragePercent "$lcaCoveragePercent" \
    -t "$threads" \
    >> "$logfile" 2>&1

{
echo "======================================="
echo "blast2rma END"
echo "End time: $(date)"
echo "Status: SUCCESS"
echo "======================================="
} >> "$logfile"
