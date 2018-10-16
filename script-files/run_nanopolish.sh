#!/usr/bin/bash 

#SBATCH --cpus-per-task=7
#SBATCH -e "%x.e.%A-%a.txt"
#SBATCH -o "%x.o.%A-%a.txt"   
#SBATCH --qos=short
#SBATCH --mem=12g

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


if [[ ! -z ${nREDO+x} ]]
then
  echo oK
  currID=$(sed -n ${SLURM_ARRAY_TASK_ID}p ${TMPdir}redo.txt )
else
  echo nOK
  currID=${SLURM_ARRAY_TASK_ID}  
  currID=$(( ${currID} + ${IDcorrection} ))
  echo $currID
fi

echo $currID


#extract current interval
currINTERVAL=$( sed -n ${currID}p ${TMPdir}intervals.txt )


if [[ ! -f ${TMPdir}nanopolish/${currID}_polished.fa ]]
then
  cd $TMPdir
  ${SINGULARITYdir}nanopolish.img  variants \
      --consensus \
      --outfile ${TMPdir}nanopolish/${currID}_polished.vcf \
      --window=$currINTERVAL \
      --reads=${TMPdir}combined.fastq \
      --bam=${TMPdir}mapped-reads_sorted.cram \
      --genome=${assemblyGENOME} \
      --threads=${SLURM_CPUS_PER_TASK} \
      --ploidy=2 \
      --min-candidate-frequency=0.1 \
      --fix-homopolymers \
      --max-haplotypes=10000 > ${TMPdir}nanopolish/${currID}_nanopolish.out
fi
