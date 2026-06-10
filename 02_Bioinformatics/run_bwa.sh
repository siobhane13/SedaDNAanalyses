#!/bin/bash
#SBATCH -p icelake
#SBATCH -N 1
#SBATCH -c 2
#SBATCH --time=04:00:00
#SBATCH --mem=12GB

fasta=$1
ref=$2

prefix=$(basename "$fasta" .fasta)

# Detect directories
refdir=$(dirname "$ref")
fastadir=$(dirname "$fasta")

# Run BWA aln
singularity exec \
    -B "$refdir":"$refdir" \
    -B "$fastadir":"$fastadir" \
    /hpcfs/groups/acad_users/containers/nf-core-eager_2.4.5-sharding.sif \
    bwa aln -n 0.01 -o 2 -l 1024 "$ref" "$fasta" > ${prefix}.sai

# Run BWA samse
singularity exec \
    -B "$refdir":"$refdir" \
    -B "$fastadir":"$fastadir" \
    /hpcfs/groups/acad_users/containers/nf-core-eager_2.4.5-sharding.sif \
    bwa samse "$ref" ${prefix}.sai "$fasta" > ${prefix}.sam
