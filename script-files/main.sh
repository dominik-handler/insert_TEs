#!/usr/bin/bash

#SBATCH --cpus-per-task=1
#SBATCH -e "%x.e.%j.txt"
#SBATCH -o "%x.o.%j.txt"
#SBATCH --qos=medium
#SBATCH --time=24:00:00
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

# ${SINGULARITYdir}filtlong.img --mean_q_weight 10 --target_bases 5000000000 ${TMPdir}combined.tmp.fastq >${TMPdir}combined.fastq

# COMMAND="${SCRIPTdir}NanoPlot.sh"
# VARI="${origVARI},STEP=filtered,INFILE=${TMPdir}combined.fastq"

# if [[ $COMPUTING == C ]]; then
# 	sbatch $COMMAND ${VARI}
# else
# 	#Simulate arrayID by adding it manually to VARI
# 	srun --cpus-per-task=5 --qos=short $COMMAND ${VARI}
# fi

###################################################################################################
###################################################################################################
###################################################################################################
#map reads against the reference genome using minimap2
INFILE=${TMPdir}combined.fastq

# #head -n 40000 ${TMPdir}combined.fastq >${TMPdir}combined_red.fastq
# #INFILE=${TMPdir}combined_red.fastq
###################################################################################################
###################################################################################################
###################################################################################################

#---------------------------------------------------------------------------------------------
#initiate track-directory
HUBdir=${OPENdir}hub/
origVARI=${origVARI},HUBdir=$HUBdir

if [[ ! -d $HUBdir || $FORCEhub == Y ]]; then
	#create HUB
	#rm -rf $HUBdir
	mkdir -p ${HUBdir}/dm6

	#create hub.txt
	printf "hub ${GENO}_tracks-for_TE_mapping\nshortLabel TEmap-tracks\nlongLabel tracks generated during the mapping of TE insertions in the $GENO genome\ngenomesFile genomes.txt\nemail dominik.handler@imba.oeaw.ac.at" >"${HUBdir}/hub.txt"
	#create genomes.txt
	printf "genome dm6\ntrackDb dm6/trackDb.txt" >"${HUBdir}/genomes.txt"

	#move reference genome to hub-direcory for CRAM
	zless ${TMPdir}ref_chr.fa >${HUBdir}/dm6/reference.fasta

	printf "track mappedRAW\ncompositeTrack on\nallButtonPair on\ntype bam\nshortLabel ${GENO}_mappedRAW\nlongLabel ${GENO} mappedRAW\nvisibility squish\n\n" >"${HUBdir}/dm6/trackDb.txt"
	printf "track flankingRegions-raw\ncompositeTrack on\nallButtonPair on\ntype bam\nshortLabel ${GENO}_flankingRegions-raw\nlongLabel ${GENO} regions flanking TE insertions in reads - non-processed\nvisibility squish\n\n" >>"${HUBdir}/dm6/trackDb.txt"
	printf "track coverage-tracks\nsuperTrack on show\ngroup regulationn\nshortLabel ${GENO}_coverage\nlongLabel ${GENO} coverage - full-length and ends\nvisibility full\nmaxHeightPixels 100:50:8\n\n" >>"${HUBdir}/dm6/trackDb.txt"

fi
#---------------------------------------------------------------------------------------------
#create minimap2 index
if [[ ! -f ${TMPdir}ref.mmi ]]; then
	awk '{
		if($1~">") {
			sub(">", ">chr")
		} 
		print
	}' ${refFASTA} > ${TMPdir}ref_chr.fa
	${SINGULARITYdir}minimap2.img -x map-ont -d ${TMPdir}ref.mmi ${TMPdir}ref_chr.fa
fi


#---------------------------------------------------------------------------------------------
#map and generate raw tracks
COMMAND="${SCRIPTdir}map_raw_to_genome.sh"
VARI="${origVARI},INFILE=$INFILE"

if [[ $COMPUTING == C ]]; then
	sbatch $COMMAND ${VARI}
else
	$COMMAND ${VARI}
fi

###################################################################################################
#map TEs to reads and generate flanking regions
COMMAND="${SCRIPTdir}map_TEs_to_reads.sh"
VARI="${origVARI},INFILE=$INFILE"

if [[ $COMPUTING == C ]]; then
	sbatch $COMMAND ${VARI}
else
	$COMMAND ${VARI}
fi

###################################################################################################
###################################################################################################
###################################################################################################
###################################################################################################
###################################################################################################
###################################################################################################
