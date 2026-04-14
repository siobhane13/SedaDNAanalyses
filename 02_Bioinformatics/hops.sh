#!/bin/bash

ml Singularity

singularity exec /hpcfs/groups/acad_users/shyrav/resources/singularity/nf-core-eager_2.4.5-sharding.sif hops -i $1 -output HOPS -m me_po -c configFile.txt

#To run need similar to 
# for s in /hpcfs/users/a1739987/eager/results/metagenomic_classification/malt/*.rma6; do sbatch -p icelake --mem=24G --time=12:00:00 hops.sh $s; done
# currently this has error as need the output not to override the previous samples
