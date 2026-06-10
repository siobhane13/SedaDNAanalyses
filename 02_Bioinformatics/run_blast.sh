#!/bin/bash

set -euo pipefail

ml BLAST+/2.13.0

infile="$1"
outdir="$2"
logdir="$3"
basename_out="$4"

logfile="${logdir}/${basename_out}.blast.log"

{
echo "======================================="
echo "BLAST START"
echo "Input: $infile"
echo "Start time: $(date)"
echo "======================================="
} > "$logfile"

blastn \
  -db /hpcfs/groups/acad_users/Refs/aus_mammals/output/aus_mammals_db \
  -num_threads "$SLURM_CPUS_PER_TASK" \
  -query "$infile" \
  -out "${outdir}/${basename_out}_blast.out" \
  2>> "$logfile"

{
echo "======================================="
echo "BLAST END"
echo "End time: $(date)"
echo "Status: SUCCESS"
echo "======================================="
} >> "$logfile"
