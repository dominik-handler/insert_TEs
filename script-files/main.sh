#!/usr/bin/bash

#SBATCH --cpus-per-task=1
#SBATCH -e "%x.e.%j.txt"
#SBATCH -o "%x.o.%j.txt"
#SBATCH --qos=long
#SBATCH --mem=4g

set -u
###################################################################################################
#extract variables
VARI=$(echo "$1" | sed 's/,/\t/g;s/"//g')
eval "$VARI"

TIME=$(date "+%s")

printf "start of pipeline\n\n" >"${OPENdir}time-log.txt"

###################################################################################################
#setup-phase

#extract fasta from pass and fail individually and merge to single fasta file
ml mawk/1.3.4-20150503

###################################################################################################
# #extract runs to analyze

# RUNs=$(echo $subRUNs | tr '~' '\t')
# nRUNs=$(echo $RUNs | tr ' ' '\t' | wc -w)

# nanoRUNs=
# for RUN in $RUNs; do
# 	nanoRUNs="$nanoRUNs -d ${TMPdir}raw/$RUN/raw/"
# done

# ###################################################################################################
# #pre-filter fastq-file from individual runs
# printf " run\tnREADS\tpercent_of_ALL\n" >${OPENdir}selected_reads.txt

# COMMAND="${SCRIPTdir}stage_reads.sh"
# VARI="OPENdir=${OPENdir},TMPdir=${TMPdir},SINGULARITYdir=${SINGULARITYdir},COMPUTING=${COMPUTING},SCRIPTdir=${SCRIPTdir},UTILITYdir=${UTILITYdir},RAW=${RAW},LOG=${LOG},polishingNAME=${polishingNAME},assemblyNAME=${assemblyNAME},assemblyRUN=${assemblyRUN},BCversion=${BCversion};subRUNs=${subRUNs},nRUNs=${nRUNs}"

# if [[ $COMPUTING == C ]]; then
# 	sbatch --wait --array=1-${nRUNs} "$COMMAND" $VARI
# else
# 	VARI=${VARI},SLURM_ARRAY_TASK_ID=1
# 	$COMMAND ${VARI}
# fi

# #combine all fastq files
# rm -rf ${TMPdir}combined.tmp.fastq
# for RUN in $RUNs; do
# 	cat ${TMPdir}prepare_reads/${RUN}_individual/selected_reads.fastq >>${TMPdir}combined.tmp.fastq
# done

# COMMAND="${SCRIPTdir}NanoPlot.sh"
# VARI="TMPdir=${TMPdir},OPENdir=${OPENdir},SINGULARITYdir=${SINGULARITYdir},STEP=raw,INFILE=${TMPdir}combined.tmp.fastq"

# if [[ $COMPUTING == C ]]; then
# 	sbatch $COMMAND ${VARI}
# else
# 	#Simulate arrayID by adding it manually to VARI
# 	srun --cpus-per-task=5 --qos=short $COMMAND ${VARI}
# fi

# ${SINGULARITYdir}filtlong.img --mean_q_weight 5 --min_length 2000 --target_bases 9000000000 ${TMPdir}combined.tmp.fastq >${TMPdir}combined.fastq

# COMMAND="${SCRIPTdir}NanoPlot.sh"
# VARI="TMPdir=${TMPdir},OPENdir=${OPENdir},SINGULARITYdir=${SINGULARITYdir},STEP=filtered,INFILE=${TMPdir}combined.fastq"

# if [[ $COMPUTING == C ]]; then
# 	sbatch $COMMAND ${VARI}
# else
# 	#Simulate arrayID by adding it manually to VARI
# 	srun --cpus-per-task=5 --qos=short $COMMAND ${VARI}
# fi

# echo $nanoRUNs

# PROCESSED_TIME=$(echo -e $(date "+%s") "$TIME" | mawk '{ print ($1-$2)/60 }')
# echo "pre-filter reads and generate combined.fastq - total_time=" "${PROCESSED_TIME}" >>"${OPENdir}time-log.txt"

# ###################################################################################################

# RAWdirs=
# rm -rf ${TMPdir}albacore-summary-locations.txt

# for RUN in $(echo $subRUNs | tr '~' '\t'); do
# 	RAWdirs="${RAWdirs} -d ${RAW}${RUN}/reads/raw/"

# 	for sumFILE in ${RAW}${RUN}/reads/${BCversion}/albacore-summary/*.txt; do
# 		echo $sumFILE >>${TMPdir}albacore-summary-locations.txt
# 	done

# done

# #index fastq file with nanopolish
# ${SINGULARITYdir}nanopolish.img index -f ${TMPdir}albacore-summary-locations.txt $RAWdirs ${TMPdir}combined.fastq

# PROCESSED_TIME=$(echo -e $(date "+%s") "$TIME" | mawk '{ print ($1-$2)/60 }')
# echo "index fast5 with nanopolish - total_time=" "${PROCESSED_TIME}" >>"${OPENdir}time-log.txt"

# ###################################################################################################

# COMMAND="${SCRIPTdir}map_with_minimap2.sh"
# VARI="TMPdir=${TMPdir},OPENdir=${OPENdir},SINGULARITYdir=${SINGULARITYdir},STEP=filtered,INFILE=${TMPdir}combined.fastq,assemblyGENOME=${assemblyGENOME}"

# if [[ $COMPUTING == C ]]; then
# 	sbatch --wait $COMMAND ${VARI}
# else
# 	#Simulate arrayID by adding it manually to VARI
# 	$COMMAND ${VARI}
# 	echo working
# fi

# PROCESSED_TIME=$(echo -e $(date "+%s") "$TIME" | mawk '{ print ($1-$2)/60 }')
# echo "map reads to assembly - total_time=" "${PROCESSED_TIME}" >>"${OPENdir}time-log.txt"

# ###################################################################################################

# #split genome into  fragments
# cd $TMPdir
# singularity exec ${SINGULARITYdir}nanopolish.img python3 /nanopolish/scripts/nanopolish_makerange.py ${assemblyGENOME} >${TMPdir}intervals.txt

# nINTERVALS=$(cat ${TMPdir}intervals.txt | wc -l)

# rm -rf ${TMPdir}nanopolish
# mkdir -p ${TMPdir}nanopolish/LOGs/
# cd ${TMPdir}nanopolish/LOGs/

# COMMAND="${SCRIPTdir}run_nanopolish.sh"
# VARI="TMPdir=${TMPdir},OPENdir=${OPENdir},SINGULARITYdir=${SINGULARITYdir},STEP=filtered,INFILE=${TMPdir}combined.fastq,assemblyGENOME=${assemblyGENOME},nINTERVALS=${nINTERVALS}"

# if [[ $COMPUTING == C ]]; then
# 	SWITCH="N"
# 	MAX=1000
# 	maxINTERVALS=$((${nINTERVALS} - $MAX))
# 	IDcorrection=0

# 	while [[ $SWITCH == "N" ]]; do
# 		VARI="TMPdir=${TMPdir},OPENdir=${OPENdir},SINGULARITYdir=${SINGULARITYdir},STEP=filtered,INFILE=${TMPdir}combined.fastq,assemblyGENOME=${assemblyGENOME},nINTERVALS=${nINTERVALS}"

# 		if [[ $IDcorrection -le $maxINTERVALS ]]; then
# 			x=a
# 		else
# 			MAX=$(($nINTERVALS - $IDcorrection))
# 			SWITCH="Y"
# 		fi
# 		echo $MAX $IDcorrection $maxINTERVALS
# 		VARI=${VARI},IDcorrection=$IDcorrection

# 		newID=$(sbatch --array=1-$MAX --parsable $COMMAND ${VARI},CHROM=)
# 		if [[ -z ${ID+x} ]]; then
# 			DEPEND=afterany:$newID
# 		else
# 			DEPEND="${DEPEND}:${newID}"
# 		fi

# 		IDcorrection=$(($IDcorrection + $MAX))
# 		sleep 1s
# 	done
# else
# 	#Simulate arrayID by adding it manually to VARI
# 	VARI=${VARI},SLURM_ARRAY_TASK_ID=1,IDcorrection=0
# 	$COMMAND ${VARI}

# fi

# sbatch --wait --wrap="sleep 10s" --dependency=$DEPEND

# find ${TMPdir}nanopolish/ -type f -empty | grep vcf |
# 	mawk '
#   {
#     n=split($1, X, /\/|_/)
#     print X[n-1]
#   }' >${TMPdir}redo.txt

# nREDO=$(cat ${TMPdir}redo.txt | wc -l)
# echo $nREDO

# if [[ $nREDO -gt 0 ]]; then
# 	cat "${SCRIPTdir}run_nanopolish.sh" |
# 		sed 's/mem=12g/mem=50g/;s/qos=short/qos=medium/' >${SCRIPTdir}run_nanopolish_mod.sh
# 	COMMAND="${SCRIPTdir}run_nanopolish_mod.sh"

# 	VARI="TMPdir=${TMPdir},OPENdir=${OPENdir},SINGULARITYdir=${SINGULARITYdir},STEP=filtered,INFILE=${TMPdir}combined.fastq,assemblyGENOME=${assemblyGENOME},nREDO=${nREDO}"

# 	if [[ $COMPUTING == C ]]; then

# 		sbatch --wait --array=1-$nREDO $COMMAND ${VARI}
# 	else
# 		#Simulate arrayID by adding it manually to VARI
# 		VARI=${VARI},SLURM_ARRAY_TASK_ID=1
# 		$COMMAND ${VARI}
# 	fi
# fi

${SINGULARITYdir}nanopolish.img vcf2fasta -g ${assemblyGENOME} ${TMPdir}nanopolish/*_polished.vcf >${TMPdir}polished_genome.fa

mv ${TMPdir}polished_genome.fa ${OPENdir}polished_genome.fa

exit
###################################################################################################
###################################################################################################
###################################################################################################
###################################################################################################
###################################################################################################
###################################################################################################
###################################################################################################
###################################################################################################
