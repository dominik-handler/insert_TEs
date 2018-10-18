#!/usr/bin/bash

#SBATCH --cpus-per-task=1
#SBATCH -e "%x.e.%j.txt"
#SBATCH -o "%x.o.%j.txt"
#SBATCH --qos=long
#SBATCH --mem=4g

set -u
###################################################################################################
#extract variables
origVARI=$1
VARI=$(echo $1 | sed 's/,/\t/g;s/"//g')
eval "$VARI"

echo $1 | tr ',' '\n'
TIME=$(date "+%s")

printf "start of pipeline\n\n" >"${OPENdir}time-log.txt"

###################################################################################################
#setup-phase

#extract fasta from pass and fail individually and merge to single fasta file
ml mawk/1.3.4-20150503

###################################################################################################
#extract runs to analyze

RUNs=$(echo $subRUNs | tr '~' '\t')
nRUNs=$(echo $RUNs | tr ' ' '\t' | wc -w)
origVARI=$origVARI,nRUNs=$nRUNs
###################################################################################################
#prepare reads for analysis

# mkdir -p ${OPENdir}prepare_reads

# #prepare statistics file
# printf " run\tnREADS\tpercent_of_ALL\n" >${OPENdir}prepare_reads/selected_reads.txt

# COMMAND="${SCRIPTdir}stage_reads.sh"
# VARI=$origVARI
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
# VARI="${origVARI},STEP=raw,INFILE=${TMPdir}combined.tmp.fastq"

# if [[ $COMPUTING == C ]]; then
# 	sbatch $COMMAND ${VARI}
# else
# 	$COMMAND ${VARI}
# fi

# ${SINGULARITYdir}filtlong.img --mean_q_weight 10 --target_bases 2000000000 ${TMPdir}combined.tmp.fastq >${TMPdir}combined.fastq

# COMMAND="${SCRIPTdir}NanoPlot.sh"
# VARI="${origVARI},STEP=filtered,INFILE=${TMPdir}combined.fastq"

# if [[ $COMPUTING == C ]]; then
# 	sbatch $COMMAND ${VARI}
# else
# 	#Simulate arrayID by adding it manually to VARI
# 	srun --cpus-per-task=5 --qos=short $COMMAND ${VARI}
# fi

exit
exit
###################################################################################################
###################################################################################################
###################################################################################################
###################################################################################################
###################################################################################################
###################################################################################################
###################################################################################################
###################################################################################################
