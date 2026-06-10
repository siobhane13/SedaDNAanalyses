#!/bin/bash
#SBATCH -p icelake
#SBATCH -N 1
#SBATCH -c 2
#SBATCH --time=02:00:00
#SBATCH --mem=8GB

sam=$1
ref=$2
prefix=$(basename "$sam" .sam)

# Detect directories
samdir=$(dirname "$sam")
refdir=$(dirname "$ref")

# Filter: MQ ≥ 25, remove unmapped
singularity exec \
    -B "$samdir":"$samdir" \
    -B "$refdir":"$refdir" \
    /hpcfs/groups/acad_users/containers/nf-core-eager_2.4.5-sharding.sif \
    samtools view -q 25 -F 4 -b "$sam" > ${prefix}.filtered.bam

# Sort
singularity exec \
    -B "$samdir":"$samdir" \
    -B "$refdir":"$refdir" \
    /hpcfs/groups/acad_users/containers/nf-core-eager_2.4.5-sharding.sif \
    samtools sort -o ${prefix}.sorted.bam ${prefix}.filtered.bam

# Index using CSI (required for large contigs)
singularity exec \
    -B "$samdir":"$samdir" \
    -B "$refdir":"$refdir" \
    /hpcfs/groups/acad_users/containers/nf-core-eager_2.4.5-sharding.sif \
    samtools index -c ${prefix}.sorted.bam
