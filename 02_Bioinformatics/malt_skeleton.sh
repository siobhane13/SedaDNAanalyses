#!/bin/bash
#SBATCH --no-requeue
#SBATCH -c 64
#SBATCH -t 72:00:00
#SBATCH --mem 1945600M
#SBATCH -N 1 -p highmem

module load Singularity

singularity exec -B /scratchdata1 /hpcfs/groups/acad_users/nextflow_repos/singularity_repos/shyamrav-nf-core-eager-2.4.5-sharding.img \
	malt-run   -J-Xmx1900g   -t 64   -v   -o .   -d malt_nt_2019Nov19_step3   -a . -f SAM   -id 85   -m BlastN   -at SemiGlobal   -top 1   -supp 0.01   -mq 100   --memoryMode load   -i \
