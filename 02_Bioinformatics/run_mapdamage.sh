#!/bin/bash
#SBATCH -p icelake
#SBATCH -N 1
#SBATCH -c 8
#SBATCH --time=24:00:00
#SBATCH --mem=32GB

bam=$1
ref=$2

prefix=$(basename "$bam" .sorted.bam)

bamdir=$(dirname "$bam")
refdir=$(dirname "$ref")

singularity exec \
    -B "$bamdir":"$bamdir" \
    -B "$refdir":"$refdir" \
    /hpcfs/groups/acad_users/containers/nf-core-eager_2.4.5-sharding.sif \
    mapDamage -i "$bam" -r "$ref" -d mapdamage_${prefix} --merge-reference-sequences
