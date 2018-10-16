#!/usr/bin/bash 

#SBATCH --cpus-per-task=14
#SBATCH -e "%x.e.%j-%a.txt"
#SBATCH -o "%x.o.%j-%a.txt"   
#SBATCH --qos=short
#SBATCH --mem=50g

TMPDIR=${SCRATCHDIR}

set -u
HOST=$( hostname )
echo $HOST 
  
###################################################################################################
#extract variables if computing on PIWI


#check if host is piwi and process variables accordingly
VARI=$(echo "$1" | sed 's/,/\t/g;s/"//g' )
eval "$VARI"


if [[ $VARI == *"COMPUTING=C"* ]]
then
  echo ${JOB_ID+x} >> "${TMPdir}jobIDs.txt"
fi 

TIME=$(date "+%s")


###################################################################################################
#setup-phase

locTMP=${TMPdir}map_reads/
mkdir -p ${locTMP}

###################################################################################################
#map reads to assembled genome using minimap2

CORES=$( echo $(( $SLURM_CPUS_PER_TASK - 2 )) )
echo $CORES cores

if [[ !  -f ${TMPdir}minimap_index.mmi ]]
then
  echo ${assemblyGENOME}
  awk -v RS=">" -v OFS="\t" '{ if(NR>1) {sub("\n", "\t", $0); gsub ("\n", "", $0); print $1,length($NF)}}' ${assemblyGENOME} > ${TMPdir}contig.sizes
  ${SINGULARITYdir}minimap2.img -d ${TMPdir}minimap_index.mmi ${assemblyGENOME}
fi

${SINGULARITYdir}minimap2.img -ax map-ont -t $CORES ${TMPdir}minimap_index.mmi ${TMPdir}combined.fastq | \
  ${SINGULARITYdir}samtools.img view -C -T ${assemblyGENOME}  | \
  ${SINGULARITYdir}samtools.img sort -o ${TMPdir}mapped-reads_sorted.cram -T ${TMPdir}mapped-reads.tmp --reference ${assemblyGENOME} -@ $CORES

${SINGULARITYdir}samtools.img index -@ $SLURM_CPUS_PER_TASK ${TMPdir}mapped-reads_sorted.cram