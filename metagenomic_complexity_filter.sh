#!/bin/bash
#SBATCH -p icelake
#SBATCH -N 1
#SBATCH -c 2
#SBATCH --time=04:00:00
#SBATCH --mem=12GB

fastq=$1

singularity exec -B /gpfs/ /hpcfs/groups/acad_users/containers/nf-core-eager_2.4.5-sharding.sif \
	bbduk.sh -Xmx10g in=${fastq} threads=2 entropymask=f entropy=0.3 out=${fastq}_lowcomplexityremoved.fq.gz 2> ${fastq}_bbduk.stats
