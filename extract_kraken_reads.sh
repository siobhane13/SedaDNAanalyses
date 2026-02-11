singularity exec /hpcfs/groups/acad_users/containers/ngspy_0.3.sif python extract_kraken_reads.py \
-k 22_SE0139_ENV270325.krakenuniq \
-s /hpcfs/users/a1739987/eager/results/metagenomic_complexity_filter/22_SE0139_ENV270325.unmapped.fastq.gz_lowcomplexityremoved.fq.gz \
-t 63143 9315 32560 190652 \
-o extracted_Tas.fastq --fastq-output
