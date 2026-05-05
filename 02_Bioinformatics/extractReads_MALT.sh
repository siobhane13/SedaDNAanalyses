#!/bin/bash

module load Singularity

CONTAINER=/hpcfs/groups/acad_users/containers/megan_6.24.20--h9ee0642_0.sif

for f in *.rma6; do

    echo "Processing $f"

    singularity exec -B /hpcfs/ "$CONTAINER" \
      read-extractor \
      -i "$f" \
      -o "${f%.rma6}_allOrders.fasta" \
      -c Taxonomy \
      -n Dasyuromorphia Diprotodontia Monotremata \
      -b

done


## This is the version to use if there are symlinks involved with the .rma6 files:
#!/bin/bash

module load Singularity

CONTAINER=/hpcfs/groups/acad_users/containers/megan_6.24.20--h9ee0642_0.sif

for f in *.rma6; do

    realf=$(readlink -f "$f")

    echo "Processing $realf"

    singularity exec \
      -B /hpcfs/ \
      -B /scratchdata1/ \
      "$CONTAINER" \
      read-extractor \
      -i "$realf" \
      -o "${f%.rma6}_allOrders.fasta" \
      -c Taxonomy \
      -n Dasyuromorphia Diprotodontia Monotremata \
      -b

done
