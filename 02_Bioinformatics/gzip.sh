#!/bin/bash
#SBATCH -p icelake
#SBATCH -c 1
#SBATCH --time=12:00:00
#SBATCH --mem=4GB
#SBATCH --output=gzip_%j.log

find /hpcfs/groups/acad_users/Refs/aus_mammals/output -type f \( -name "*.fna" -o -name "*.fasta" \) -print0 | xargs -0 -P 8 gzip
