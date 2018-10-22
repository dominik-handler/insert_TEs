#!/usr/bin/bash

#SBATCH --cpus-per-task=14
#SBATCH -e "%x.e.%j-%a.txt"
#SBATCH -o "%x.o.%j-%a.txt"
#SBATCH --qos=medium
#SBATCH --mem=30g

TMPDIR=${SCRATCHDIR}

set -u
HOST=$(hostname)
echo $HOST

###################################################################################################
#extract variables if computing on PIWI

#check if host is piwi and process variables accordingly
VARI=$(echo "$1" | sed 's/,/\t/g;s/"//g')
eval "$VARI"

if [[ $VARI == *"COMPUTING=C"* ]]; then
	echo ${JOB_ID+x} >>"${TMPdir}jobIDs.txt"
fi

TIME=$(date "+%s")

###################################################################################################
#setup-phase

locTMP=${TMPdir}map_reads/
mkdir -p ${locTMP}

###################################################################################################
#map reads to assembled genome using minimap2

CORES=$(echo $(($SLURM_CPUS_PER_TASK - 1)))
echo $CORES cores


#---------------------------------------------------------------------------------------------
#mapping with NGMLR
${SINGULARITYdir}ngmlr.img -x ont -t $CORES -r ${TMPdir}ref_chr.fa -q $INFILE | 
	${SINGULARITYdir}samtools.img view -bS - |
	${SINGULARITYdir}samtools.img sort -o ${HUBdir}dm6/mapped-reads_ngmlr.bam -@ $CORES

${SINGULARITYdir}samtools.img index ${HUBdir}dm6/mapped-reads_no2nd.bam

printf "track RAW_ngmlr\ntype bam\nbamColorMode strand\nshowNames on\nmaxWindowToDraw 10000000\nvisibility squish\nbigDataUrl ${HTTP}${GENO}/minTE_${minTEsize}/hub/dm6/mapped-reads_ngmlr.bam\nshortLabel RAW mapping - ngmlr\nlongLabel mapping of raw reads using ngmlr\nparent mappedRAW\n\n" >>"${HUBdir}/dm6/trackDb.txt"

