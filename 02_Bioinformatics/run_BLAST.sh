FASTA_DIR=$1

for l in ${FASTA_DIR}/*_allOrders.fasta; do
    echo "Submitting $l"
    sbatch -A strategic -p highmem --mem 800G run_blast.sh "$l"
done
