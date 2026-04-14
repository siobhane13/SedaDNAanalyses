#!/bin/bash
SCRIPT_DIR=$( cd -- "$( dirname -- "${BASH_SOURCE[0]}" )" &> /dev/null && pwd )

module purge
module load Singularity

while getopts ":i:o:k:r:t:aeR:h" option; do
    case $option in
        i) indir=$OPTARG ;;
        o) outdir="$OPTARG/kraken_filtering" ;;
        k) uniq_kmer=$OPTARG ;;
        r) tax_reads=$OPTARG ;;
        t) ratio=$OPTARG ;;
        a) only_ratio="--only_ratio" ;;
        e) only_reads="--only_reads" ;;
        R) rank=$OPTARG ;;
        h) echo "Help"; exit ;;
        \?) echo "Error: Invalid option"; exit 1 ;;
    esac
done

shift $((OPTIND - 1))

[[ -z $uniq_kmer ]] && uniq_kmer=1000
[[ -z $tax_reads ]] && tax_reads=100
[[ -z $ratio ]] && ratio=1
[[ -z $only_ratio ]] && only_ratio=""
[[ -z $only_reads ]] && only_reads=""
[[ -z $rank ]] && rank="species"
[[ -z $indir ]] && echo "No indir" && exit 1
[[ -z $outdir ]] && echo "No outdir" && exit 1

param_summary=""
[[ "${only_ratio}" == "" ]] && param_summary="${param_summary}_k${uniq_kmer}_r${tax_reads}"
[[ "${only_read}" == "" ]] &&  param_summary="${param_summary}_t${ratio}"

outdir=${outdir}${param_summary}


echo -e "Running with\n\tkmer:$uniq_kmer\n\ttaxreads:$tax_reads\n\tratio:$ratio\n\tonly_ratio:$only_ratio\n\tonly_reads:$only_reads\n\trank:$rank\n\tindir:$indir\n\toutdir:$outdir"
mkdir -p ${outdir}/{formatted,plots}
for report in $(ls ${indir}/*report); do
    new_report=$(basename $report | sed 's/.report/.formatted.report/')
    sed -e "s/\r//g" ${report} > ${outdir}/formatted/${new_report}

    singularity exec -B /gpfs/ /hpcfs/groups/acad_users/containers/ngspy_0.3.sif \
        python3 ${SCRIPT_DIR}/krakenuniq_filter.py \
            --krakenuniq_report ${outdir}/formatted/${new_report} --n_unique_kmers $uniq_kmer --n_tax_reads $tax_reads --ratio $ratio \
	    --rank $rank $only_ratio $only_reads 
done

module purge
module load R/4.3.1-foss-2021b


Rscript ${SCRIPT_DIR}/krakenuniq_abundances.R ${outdir}/formatted ${outdir}/abundance
Rscript ${SCRIPT_DIR}/plot_abundances.R ${outdir}/abundance ${outdir}/plots
