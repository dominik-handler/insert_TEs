#!/usr/bin/bash

#SBATCH --cpus-per-task=2
#SBATCH -e "%x.e.%j.txt"
#SBATCH -o "%x.o.%j.txt"
#@ #SBATCH --time=24:00:00
#@ #SBATCH --qos=medium
#SBATCH --mem=10g

hostname

set -u
###################################################################################################
#extract variables
VARI=$1
splitVARI=$(echo "$1" | sed 's/,/\t/g;s/"//g')
eval "$splitVARI"
echo $1 | tr ',' '\n'

TIME=$(date "+%s")
source ${SCRIPTdir}tools
LC_ALL=C

printf "start of pipeline\n\n" >${OPENdir}time-log.txt

###################################################################################################
#setup-phase

TMPdirRAW=$TMPdir

#load tools
source ${SCRIPTdir}tools

#define thread-variable
THREADS=$(($SLURM_CPUS_PER_TASK * 2))

###################################################################################################
#preset hub

#extract name used for assembly
ASSEMBLYversion=$(cat ${ASSEMBLYhub}hub.txt | head -n 1 | awk '{ print $NF}')
VARI="${VARI},ASSEMBLYversion=${ASSEMBLYversion}"

#---------------------------------------------------------------------------------------------
#prepare hub for visualization of TE related tracks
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

if [[ ! -s ${TMPdir}assembly.fa ]]; then
  seqkit fx2tab ${assemblyFASTA} |
    awk -v OFS="\t" -v TMP=$TMPdir '{
      old=$1
      split($1,splitNAME,/:/)
      $1=splitNAME[1]
      print $1,old > TMP "name-conversion.txt"
      print
    }' | 
    seqkit tab2fx --line-width 0 > ${TMPdir}assembly.fa
fi

assemblyFASTA=${TMPdir}assembly.fa
VARI=$VARI,assemblyFASTA=${TMPdir}assembly.fa

###################################################################################################
#prepare input nanopore reads

if [[ ! -s ${TMPdir}reads.fastq || $FORCE == Y ]]; then
  #@ filtlong --mean_q_weight 10 --target_bases 10000000000 ${nanoporeFASTQ} >${TMPdir}reads.fastq

  #copy over reads used for scaffolding
  seqkit fx2tab $nanoporeFASTQ |
    awk '{ print ">"$1"\n"$2}' >${TMPdir}reads.fastq

  COMMAND="${SCRIPTdir}NanoPlot.sh"
  VARI="${VARI},STEP=filtered,INFILE=${TMPdir}reads.fastq"
  sbatch $COMMAND ${VARI}
fi

###################################################################################################
###################################################################################################
###################################################################################################
#map reads against the genome using minimap2
INFILE=${TMPdir}reads.fastq

#@ #! remove head to allow processing of full files
#@ head -n 40000 ${TMPdir}reads.fastq >${TMPdir}combined_red.fastq
#@ INFILE=${TMPdir}combined_red.fastq
###################################################################################################
###################################################################################################
###################################################################################################

#---------------------------------------------------------------------------------------------
#create minimap2 index
if [[ ! -s ${TMPdir}ref.mmi ]]; then
  minimap2 -x map-ont -t $THREADS -d ${TMPdir}ref.mmi ${assemblyFASTA}
  seqkit fx2tab --length -n ${assemblyFASTA} | awk -v OFS="\t" '{print $1,$2}' |
    LC_COLLATE=C sort -k1,1 >${TMPdir}chrom.size
fi

###################################################################################################
#map TEs to reads and generate flanking regions
COMMAND="${SCRIPTdir}identify_and_classify_TEs.sh"
VARI="${VARI},INFILE=$INFILE"

if [[ ! -s ${TMPdir}insertions_to_process.txt ]]; then
  if [[ $COMPUTING == C ]]; then
    sbatch --wait $COMMAND ${VARI}
  else
    $COMMAND ${VARI}
  fi
fi

###################################################################################################
#insert TEs into the genome

nMissingTEs=$(cat ${TMPdir}insertions_to_process.txt | wc -l)
COMMAND="${SCRIPTdir}insertTEs.sh"
VARI="${VARI},INFILE=$INFILE"


if [[ $COMPUTING == C || $multiCLUSTER == Y ]]; then
  rm -rf ${TMPdir}insert_TEs/*
  #nMissingTEs=30
  sbatch --array=1-$nMissingTEs --wait $COMMAND ${VARI}
else
  if [[ $multiLOCAL == Y ]]; then
    nMissingTEs=10
    rm -rf ${TMPdir}insert_TEs/*
    for i in $(seq 1 $nMissingTEs); do
      $COMMAND ${VARI},SLURM_ARRAY_TASK_ID=$i | tee ${OPENdir}insertTEs.log.${i}.txt 
    done
  else
    nMissingTEs=1
    $COMMAND ${VARI},SLURM_ARRAY_TASK_ID=20 | tee ${OPENdir}insertTEs.log.txt 
  fi
fi


#assemble logs into big table
rm -rf  ${TMPdir}all.log
rm -rf ${TMPdir}headers.txt
for i in $(seq 1 $nMissingTEs); do
  sort -k1,1n ${TMPdir}insert_TEs/${i}/log.txt  | sed 's/=/\t/g;s/:-:/\t/g' | cut -f 3 | tr '\n' '\t' >>${TMPdir}all.log 
  printf "\n" >>${TMPdir}all.log
done

sed 's/=/\t/g' ${TMPdir}insert_TEs/1/log.txt | cut -f 1 |sort -k1,1n  | uniq | sed 's/:-:/\t/g' | cut -f 2 | tr '\n' '\t' > ${OPENdir}TEinsertions.log 
printf "\n" >> ${OPENdir}TEinsertions.log
cat ${TMPdir}all.log  >> ${OPENdir}TEinsertions.log


tail -n +2 ${OPENdir}TEinsertions.log | cut -f 1  | sort | uniq -c

exit
###################################################################################################
###################################################################################################
#run annotation script
#start the annotation pipeline for the plished assembly
COMMAND="/groups/brennecke/handler/scripts/nanopore/assembly-tools/annotate_assembly/annotate_assembly.sh -A ${OPENdir}assembly.TEfilled.fa -N ${assemblyVERSION}_TEinserted -r ${INFILE} -DHF"
echo $COMMAND
eval $COMMAND

###################################################################################################
###################################################################################################
###################################################################################################
###################################################################################################

#@ #---------------------------------------------------------------------------------------------
#@ #map and generate raw tracks
#@ COMMAND="${SCRIPTdir}map_raw_to_genome.sh"
#@ VARI="${VARI},INFILE=$INFILE"

#@ if [[ $COMPUTING == C ]]; then
#@   sbatch $COMMAND ${VARI}
#@ else
#@   $COMMAND ${VARI}
#@ fi
