singularity exec -B /hpcfs/ /hpcfs/groups/acad_users/containers/nf-core-eager_2.4.5-sharding.sif bwa index /hpcfs/groups/acad_users/Refs/aus_mammals/output/Wallabia_bicolor_HiC.fasta

#This is required to run the submit_all.sh script where bwa is used as bwa requires a bwa index
#change the last path to wherever the .fasta file is located
