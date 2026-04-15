#!/bin/bash
#SBATCH -c 1
#SBATCH --mem=10G #Can increase to 64G if want to still run in 24 hours (some may still fail though)
#SBATCH -p icelake
#SBATCH --time 72:00:00 #Can alter to 24 if smaller files
#SBATCH -N 1

#Siobhan Esther Evans
#20191114
#Usage: Count the proportion and frequencies of ATCG from 5' and 3' ends of the reads of a fastA or fastQ file

#Number of bases from the sequence termini you want to look at
N_bp=20

#Number of bases to trim at the end
TRIM=2

Count_ATCG(){
	FILE=$1
	N_bp=$2
	TRIM=$3
	PREFIX=$4

	#SEQ=`cat $FILE | awk 'NR%2==0{print}' ` #fastA file input; use zcat if  data is compressed
	#SEQ=`zcat $1 | awk 'NR%4==2{print}' ` #fastQ file input; use zcat if  data is compressed
	
	#echo $SEQ | tr " " \\n | cut -c $N_bp | grep -c A 
	echo -e Position_from_5end"\t"A_freq"\t"T_freq"\t"C_freq"\t"G_freq"\t"Total > ${PREFIX}_5_end_freq
	echo -e Position_from_3end"\t"A_freq"\t"T_freq"\t"C_freq"\t"G_freq"\t"Total > ${PREFIX}_3_end_freq

	for ((i=$((TRIM + 1)); i<=${N_bp}; i++)); do 
		A_freq_5=$(zcat $FILE | awk 'NR%4==2{print}' | tr " " \\n | cut -c ${i} | grep -c A)
		T_freq_5=$(zcat $FILE | awk 'NR%4==2{print}' | tr " " \\n | cut -c ${i} | grep -c T)
		C_freq_5=$(zcat $FILE | awk 'NR%4==2{print}' | tr " " \\n | cut -c ${i} | grep -c C)
		G_freq_5=$(zcat $FILE | awk 'NR%4==2{print}' | tr " " \\n | cut -c ${i} | grep -c G)
		Tot_freq_5=$(zcat $FILE | awk 'NR%4==2{print}' | tr " " \\n | cut -c ${i} | wc -l)
		echo -e $i"\t"${A_freq_5}"\t"${T_freq_5}"\t"${C_freq_5}"\t"${G_freq_5}"\t"${Tot_freq_5} >>  ${PREFIX}_5_end_freq
	
		A_freq_3=$(zcat $FILE | awk 'NR%4==2{print}' | tr " " \\n | rev | cut -c ${i} | grep -c A)
		T_freq_3=$(zcat $FILE | awk 'NR%4==2{print}' | tr " " \\n | rev | cut -c ${i} | grep -c T)
		C_freq_3=$(zcat $FILE | awk 'NR%4==2{print}' | tr " " \\n | rev | cut -c ${i} | grep -c C)
		G_freq_3=$(zcat $FILE | awk 'NR%4==2{print}' | tr " " \\n | rev | cut -c ${i} | grep -c G)
		Tot_freq_3=$(zcat $FILE | awk 'NR%4==2{print}' | tr " " \\n | rev | cut -c ${i} |cut -c ${i} | wc -l)
		echo -e $i"\t"${A_freq_3}"\t"${T_freq_3}"\t"${C_freq_3}"\t"${G_freq_3}"\t"${Tot_freq_3} >>  ${PREFIX}_3_end_freq
	done

}

export -f Count_ATCG

FILE=$1
PREFIX=$(echo "$FILE" \
  | sed 's/\.unmapped\.fastq\.gz_lowcomplexityremoved\.fq\.gz$//' \
  | awk -F'_' '{print $1 $2 "_" $3}') 

echo $FILE
Count_ATCG $FILE $N_bp $TRIM $PREFIX

for file in $(echo "${PREFIX}_5_end_freq ${PREFIX}_3_end_freq"); do \
	echo -e Position_from_5end"\t"A"\t"T"\t"C"\t"G > ${file/_freq/_prop}
	cat $file | awk 'BEGIN{OFS="\t"}(NR>1){print $1, $2/$6, $3/$6, $4/$6, $5/$6}' >> ${file/_freq/_prop}
done
