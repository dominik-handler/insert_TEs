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
#mapping with default settings
${SINGULARITYdir}minimap2.img -ax map-ont -t $CORES ${TMPdir}ref.mmi $INFILE | 
	${SINGULARITYdir}samtools.img view -bS - |
	${SINGULARITYdir}samtools.img sort -o ${locTMP}mapped-reads_default.bam -@ $CORES

cp ${locTMP}mapped-reads_default.bam ${HUBdir}dm6/mapped-reads_default.bam
${SINGULARITYdir}samtools.img index ${HUBdir}dm6/mapped-reads_default.bam

awk -v FS="\n" -v RS="\n\n" -v OFS="\t" -v ORS="\n\n" '{
  if($1 != "track RAW_default") print 
}' ${HUBdir}/dm6/trackDb.txt >${HUBdir}/dm6/trackDb.tmp
mv ${HUBdir}/dm6/trackDb.tmp ${HUBdir}/dm6/trackDb.txt

printf "track RAW_default\ntype bam\nbamColorMode strand\nshowNames on\nmaxWindowToDraw 10000000\nvisibility squish\nbigDataUrl ${HTTP}${GENO}/minTE_${minTEsize}/hub/dm6/mapped-reads_default.bam\nshortLabel RAW mapping - default\nlongLabel mapping of raw reads mapped with default minimap2 settings\nparent mappedRAW\n\n" >>"${HUBdir}/dm6/trackDb.txt"

#---------------------------------------------------------------------------------------------
mapping suppressing 2nd mappings
${SINGULARITYdir}minimap2.img --secondary=no -ax map-ont -t $CORES ${TMPdir}ref.mmi $INFILE | 
	${SINGULARITYdir}samtools.img view -bS - |
	${SINGULARITYdir}samtools.img sort -o ${locTMP}mapped-reads_no2nd.bam -@ $CORES

cp ${locTMP}mapped-reads_no2nd.bam ${HUBdir}dm6/mapped-reads_no2nd.bam
${SINGULARITYdir}samtools.img index ${HUBdir}dm6/mapped-reads_no2nd.bam

awk -v FS="\n" -v RS="\n\n" -v OFS="\t" -v ORS="\n\n" '{
  if($1 != "track RAW_no2nd") print 
}' ${HUBdir}/dm6/trackDb.txt >${HUBdir}/dm6/trackDb.tmp
mv ${HUBdir}/dm6/trackDb.tmp ${HUBdir}/dm6/trackDb.txt

printf "track RAW_no2nd\ntype bam\nbamColorMode strand\nshowNames on\nmaxWindowToDraw 10000000\nvisibility squish\nbigDataUrl ${HTTP}${GENO}/minTE_${minTEsize}/hub/dm6/mapped-reads_no2nd.bam\nshortLabel RAW mapping - no2nd\nlongLabel mapping of raw reads not allowing 2nd alignments\nparent mappedRAW\n\n" >>"${HUBdir}/dm6/trackDb.txt"

###################################################################################################
PROCESSED_TIME=$(echo -e $(date "+%s") "$TIME" | mawk '{ print ($1-$2)/60 }' )
echo "mapping of raw-reads to the genome - processing_time="	"${PROCESSED_TIME}" >> "${OPENdir}time-log.txt"

exit


#need to revisit the conversion to bam -- potentially it is better to rename the reads to indicate right away which portion of the read is contained in the mapping... then it would be back map each mapping portion to the TEs and filter TE only mappings. 
#	maybe I can also use the mapping number for the fragment, but I don't know how varied splittings for the individual reads can be 
#---------------------------------------------------------------------------------------------
#generate bed-files 

ml bedtools/2.27.1-foss-2017a
bamToBed  -i ${HUBdir}dm6/mapped-reads_no2nd.bam > ${locTMP}mapped_raw.bed

genomeCoverageBed -split -ibam ${HUBdir}dm6/mapped-reads_no2nd.bam -strand + -5 -bg -g $chromLENGTH &>${locTMP}error.txt  | head  

