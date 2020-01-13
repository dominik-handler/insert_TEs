#!/usr/bin/bash

#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=2g
#SBATCH -e "%x.e.%j.txt"
#SBATCH -o "%x.o.%j.txt"
#SBATCH --qos=medium
#SBATCH --time=12:00:00

hostname

set -u

###################################################################################################
#extract variables
VARI=$1
splitVARI=$(echo "$1" | sed 's/,/\t/g;s/"//g')

eval "$splitVARI"
echo "$1" | sed 's/,/\n/g;s/"//g'

#initiate time variables
DATE=$(date)
TIME=$(date "+%s")
TIMEx=$TIME

#print starting comment to time-log
printf "start of processing \n\n" >${OPENdir}time-log.txt

###################################################################################################
#setup-phase

source ${SCRIPTdir}tools

#preset hub
ASSEMBLYversion=$(cat ${ASSEMBLYhub}hub.txt | head -n 1 | awk '{ print $NF}')
VARI="${VARI},ASSEMBLYversion=${ASSEMBLYversion}"

#---------------------------------------------------------------------------------------------
if [[ ! -d ${ASSEMBLYhub}${ASSEMBLYversion}/map-TEs/ || $FORCE == Y || $FORCEhub == Y ]]; then

  #do not continue until file is unblocked by other process
  while [[ -f ${ASSEMBLYhub}wait.txt ]]; do
    sleep 10s
  done

  #block trackDb from other processes
  touch ${ASSEMBLYhub}wait.txt

  #create folder for files
  rm -rf ${ASSEMBLYhub}${ASSEMBLYversion}/map-TEs/
  mkdir ${ASSEMBLYhub}${ASSEMBLYversion}/map-TEs/

  #remove entry from all files
  cp ${ASSEMBLYhub}groups.txt ${ASSEMBLYhub}groups.txt.backup
  awk -v FS="\n" -v RS="\n\n" -v OFS="\t" -v ORS="\n\n" -v NAME="map-TEs" '
  {
    if( $0 !~ NAME ) print
  }' ${ASSEMBLYhub}groups.txt >${TMPdir}groups.tmp
  mv ${TMPdir}groups.tmp ${ASSEMBLYhub}groups.txt

  cp ${ASSEMBLYhub}${ASSEMBLYversion}/trackDb.txt ${ASSEMBLYhub}${ASSEMBLYversion}/trackDb.txt.backup
  awk -v FS="\n" -v RS="\n\n" -v OFS="\t" -v ORS="\n\n" -v NAME="map-TEs" '
  {
    if( $0 !~ NAME ) print
  }' ${ASSEMBLYhub}${ASSEMBLYversion}/trackDb.txt >${TMPdir}trackDb.tmp
  mv ${TMPdir}trackDb.tmp ${ASSEMBLYhub}${ASSEMBLYversion}/trackDb.txt

  #add AP-hub into groups.txt
  printf "name map-TEs\nlabel map-TEs\npriority 1\n defaultIsClosed 0\n\n" >>${ASSEMBLYhub}groups.txt

  #unblock hub for other tools
  rm -rf ${ASSEMBLYhub}wait.txt
fi

###################################################################################################
#prepare input nanopore reads

if [[ ! -f ${TMPdir}reads.fastq || $FORCE == Y ]]; then
  filtlong --mean_q_weight 10 --target_bases 5000000000 ${nanoporeFASTQ} >${TMPdir}reads.fastq
fi

#@ COMMAND="${SCRIPTdir}NanoPlot.sh"
#@ VARI="${VARI},STEP=filtered,INFILE=${TMPdir}reads.fastq"

#@ if [[ $COMPUTING == C ]]; then
#@   sbatch $COMMAND ${VARI}
#@ else
#@   #Simulate arrayID by adding it manually to VARI
#@   srun --cpus-per-task=5 --qos=short $COMMAND ${VARI}
#@ fi

#@ ###################################################################################################
#@ ###################################################################################################
#@ ###################################################################################################
#@ #map reads against the genome using minimap2
INFILE=${TMPdir}reads.fastq

#@ #! remove head to allow processing of full files
#@ head -n 40000 ${TMPdir}reads.fastq >${TMPdir}combined_red.fastq
#@ INFILE=${TMPdir}combined_red.fastq
###################################################################################################
###################################################################################################
###################################################################################################

#---------------------------------------------------------------------------------------------
#create minimap2 index
if [[ ! -f ${TMPdir}ref.mmi ]]; then
  ${SINGULARITYdir}minimap2.simg minimap2 -x map-ont -d ${TMPdir}ref.mmi ${assemblyFASTA}
  seqkit fx2tab --length -n ${assemblyFASTA} | awk -v OFS="\t" '{print $1,$2}' |
    LC_COLLATE=C sort -k1,1 >${TMPdir}chrom.size

fi

#@ #@ #---------------------------------------------------------------------------------------------
#@ #map and generate raw tracks
#@ COMMAND="${SCRIPTdir}map_raw_to_genome.sh"
#@ VARI="${VARI},INFILE=$INFILE"

#@ if [[ $COMPUTING == C ]]; then
#@   sbatch $COMMAND ${VARI}
#@ else
#@   $COMMAND ${VARI}
#@ fi

###################################################################################################
#map TEs to reads and generate flanking regions
COMMAND="${SCRIPTdir}map_TEs_to_reads.sh"
VARI="${VARI},INFILE=$INFILE"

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
