#!/bin/bash
#SBATCH -p icelake
#SBATCH -N 1
#SBATCH -c 16
#SBATCH --time=24:00:00
#SBATCH --mem=32GB

module load Singularity/3.10.5

while getopts r:o:s:m:t:n: flag
do
    case "${flag}" in
        r) RUNFOLDER=${OPTARG};;
        o) OUTPUT_DIR=${OPTARG};;
        s) SAMPLESHEET=${OPTARG};;
        m) USE_BASE_MASK=${OPTARG};;
        t) TILES=${OPTARG};;
        n) NO_SPLIT_LANES=${OPTARG};;
    esac
done

if [ -z ${RUNFOLDER} ] || [ -z ${OUTPUT_DIR} ] || [ -z ${SAMPLESHEET} ]; then
    echo "Did not provide one of:"
    echo "Runfolder (-r): ${RUNFOLDER}"
    echo "Runfolder (-o): ${OUTPUT_DIR}"
    echo "Runfolder (-s): ${SAMPLESHEET}"
    exit 1
fi

if [ ! -z $USE_BASE_MASK ]; then
    base_mask_line="--use-bases-mask ${USE_BASE_MASK}"
fi

if [ ! -z $TILES ]; then
    tiles_line="--tiles ${TILES}"
fi

if [ ! -z $NO_SPLIT_LANES ]; then
    no_split_lanes="--no-lane-splitting"
fi

mkdir -p ${OUTPUT_DIR}

singularity exec -B /gpfs/ /hpcfs/users/a1739987/container/bcl2fastq_v2.20.0.sif bcl2fastq -p 8 \
    --runfolder-dir ${RUNFOLDER} \
    --output-dir ${OUTPUT_DIR} \
    --sample-sheet ${SAMPLESHEET} \
    ${base_mask_line} ${tiles_line} ${no_split_lanes}
