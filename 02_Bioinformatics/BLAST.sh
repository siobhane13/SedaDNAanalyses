#!/bin/bash

module load BLAST+/2.13.0

QUERY=$1
DB=/hpcfs/groups/acad_users/Refs/aus_mammals/output

outFile=$(basename "$QUERY" .fasta)

blastn \
  -task megablast \
  -query "$QUERY" \
  -db "$DB" \
  -out "/hpcfs/users/a17399887/eager/results/metagenomic_classification/malt/BLAST/blast_out/${outFile}_blast.out" \
  -outfmt 6 \
  -num_threads 8
