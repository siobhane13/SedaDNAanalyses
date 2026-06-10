#!/bin/bash

INPUT_DIR=$1
REFERENCE=$2

for fasta in "$INPUT_DIR"/*.fasta; do
    base=$(basename "$fasta" .fasta)

    # Submit BWA job WITH reference
    bwa_job=$(sbatch --parsable /hpcfs/users/a1739987/script/run_bwa.sh "$fasta" "$REFERENCE")

    # Submit filtering job AFTER BWA finishes
    filter_job=$(sbatch --parsable --dependency=afterok:$bwa_job \
        /hpcfs/users/a1739987/script/run_filter.sh "$INPUT_DIR/${base}.sam" "$REFERENCE")

    # Submit mapDamage AFTER filtering finishes
    sbatch --dependency=afterok:$filter_job \
        /hpcfs/users/a1739987/script/run_mapdamage.sh "$INPUT_DIR/${base}.sorted.bam" "$REFERENCE"
done
