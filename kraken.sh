#!/bin/bash
#SBATCH -p icelake
#SBATCH -N 1
#SBATCH -c 64
#SBATCH --time=48:00:00
#SBATCH --mem=200GB

fastq=$1
prefix=$2

DB=/hpcfs/groups/acad_users/Metagenomic_screening_db/KRAKENUNIQ_databases/KrakenUniq_database_based_on_full_NCBI_NT_from_December_2020/

ml Singularity

singularity exec -B /gpfs/ /hpcfs/groups/acad_users/containers/krakenuniq_1.0.4--pl5321h6dccd9a_1.sif krakenuniq --preload-size 100G --db ${DB} \
    --fastq-input ${fastq} \
    --threads 64 \
    --output results/kraken/${prefix} \
    --report-file ${prefix}.report \
    --gzip-compressed --only-classified-out
