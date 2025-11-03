#!/bin/bash


indir=$1
module purge
module load Singularity

mkdir -p output/{formatted,abundance,plots}
for report in $(ls ${indir}/*report); do
    new_report=$(basename $report | sed 's/.report/.formatted.report/')
    sed -e "s/\r//g" ${report} > output/formatted/${new_report}

    singularity exec -B /gpfs/ /hpcfs/groups/acad_users/containers/ngspy_0.3.sif \
        python3 /hpcfs/groups/acad_users/shyrav/projects/metagenomic_screening/krakenuniq/krakenuniq_filter.py \
            output/formatted/${new_report} 1000 100
done

module purge
module load R/4.3.1-foss-2021b

Rscript /hpcfs/groups/acad_users/shyrav/projects/metagenomic_screening/krakenuniq/krakenuniq_abundances.R output/formatted ./output/abundance
Rscript /hpcfs/groups/acad_users/shyrav/projects/metagenomic_screening/krakenuniq/plot_abundances.R ./output/abundance ./output/plots
#Must change these Rscript paths if coming from elsewhere (also found in /hpcfs/users/a1739987/eager/results/kraken/)
