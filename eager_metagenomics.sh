#!/bin/bash
#SBATCH --mail-type=END
#SBATCH --mail-type=FAIL
#SBATCH --mail-user=a1739987@adelaide.edu.au

DATABASE='/hpcfs/groups/acad_users/Metagenomic_screening_db/malt_nt_2019Nov19_step3'
TAXA='/hpcfs/users/a1739987/eager/hops_species_name_final.txt'

module use /apps/skl/modules/all
module load Nextflow/21.03.0

nextflow run /hpcfs/groups/acad_users/shyrav/resources/eager-v2.4.5-sharding-adna-trim-l25/ -c /hpcfs/users/a1739987/eager/metagenomic.config \
	-with-singularity \
	-profile singularity \
	-resume \
	--input '/hpcfs/users/a1739987/eager/eager_input.tsv' \
	--fasta '/hpcfs/groups/acad_users/Refs/PhiX/Sequence/WholeGenomeFasta/genome.fa' \
	--fasta_index '/hpcfs/groups/acad_users/Refs/PhiX/Sequence/WholeGenomeFasta/genome.fa.fai' \
	--bwa_index '/hpcfs/groups/acad_users/Refs/PhiX/Sequence/BWAIndex' \
	--complexity_filter_poly_g \
    --run_adna_trim \
    --adna_trim_path '/hpcfs/groups/acad_users/shyrav/resources/adna/adna-trim' \
	--shard_bwa \
    --chunk_size 10000000 \
    --mapper 'bwaaln' \
    --bwaalnn 0.01 \
    --bwaalno 2 \
    --bwaalnl 1024 \
 	--run_bam_filtering \
	--bam_mapping_quality_threshold 20 \
	--bam_unmapped_type 'fastq' \
	--dedupper dedup \
	--dedup_all_merged \
	--metagenomic_complexity_filter \
	--run_metagenomic_screening \
	--metagenomic_tool 'malt' \
	--percent_identity 85 \ #default is 85
	--malt_mode \ #default blsatN
	--malt_alignment_mode \ #default SemiGlobal
	--malt_min_support_mode \ #default percent
	--malt_min_support_percent \ #default is 0.01 - Raph has a paper recommending 0.1
	--malt_sam_output \ #remove for big data
	--database ${DATABASE} \
	--run_maltextract \
	--maltextract_taxon_list ${TAXA} \
	--maltextract_ncbifiles '/hpcfs/users/a1739987/eager' \ #'/hpcfs/groups/acad_users/vilma/dawn_validation/HOPS' ncbi.map and ncbi.tree
	--maltextract_filter 'def_anc' \
	--maltextract_megansummary \
	--maltextract_percentidentity 85 #default is 85
