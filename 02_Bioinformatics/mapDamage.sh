#!/bin/bash
#SBATCH -p icelake
#SBATCH -N 1
#SBATCH -c 2
#SBATCH --time=04:00:00
#SBATCH --mem=12GB

fastq=$1

singularity exec -B /gpfs/ /hpcfs/groups/acad_users/containers/mapdamage2_2.2.2--pyr43hdfd78af_0.sif mapDamage
