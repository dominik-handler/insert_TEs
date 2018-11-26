#!/usr/bin/bash

#SBATCH --cpus-per-task=14
#SBATCH -e "%x.e.%j-%a.txt"
#SBATCH -o "%x.o.%j-%a.txt"
#SBATCH --qos=medium
#SBATCH --time=24:00:00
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

locTMP=${TMPdir}map_TEs_to_reads/
mkdir -p ${locTMP}

###################################################################################################
#map reads to assembled genome using minimap2

CORES=$(echo $(($SLURM_CPUS_PER_TASK - 1)))
echo $CORES cores

#---------------------------------------------------------------------------------------------
#create minimap2 index
if [[ ! -f ${locTMP}reads.mmi ]]; then
	${SINGULARITYdir}minimap2.img -x map-ont -d ${locTMP}reads.mmi $INFILE
fi
	${SINGULARITYdir}minimap2.img -x map-ont -d ${locTMP}TEs.mmi $TEconsensus

#---------------------------------------------------------------------------------------------
#mapping with default settings

${SINGULARITYdir}minimap2.img -x map-ont -t $CORES ${locTMP}TEs.mmi $INFILE |
  sort -k1,1 -k3,3n >${locTMP}mapped-reads_to_TEs.paf

#---------------------------------------------------------------------------------------------
#generate bed-file for flanking regions
awk -v OFS="\t" '
{
  if(NR==1){
    oldREAD=$1
    oldLENGTH=$2
    oldSTART=$3
    oldEND=$4
    TEfract=($9-$8)*100/$7
    TE=$6":"$8"-"$9"::"$5"_"TEfract"%"
    usEND=0
    if($5=="+") {
      PLUS+=TEfract
    }else{
      MINUS+=TEfract
    }
  }else{
    if($1==oldREAD && $3 <= oldEND+100){
      oldEND=$4
      TEfract=($9-$8)*100/$7
      TE=TE":~:"$6":"$8"-"$9"_"TEfract"%"
      if($5=="+") {
        PLUS+=TEfract
      }else{
        MINUS+=TEfract
      }
    }else{
      if(oldSTART-usEND > 1000){
        usDIST=1000
      }else{
        usDIST=oldSTART-usEND
      }
      if($1==oldREAD){
        if($3-oldEND > 1000){
          dsDIST=1000
        }else{
          dsDIST=$3-oldEND
        }
      }else{
        if(oldLENGTH-oldEND > 1000){
          dsDIST=1000
        }else{
          dsDIST=oldLENGTH-oldEND
        }

      }
      if(length(TE)>200){
        TE=substr(TE,1,200)
      }
      if(PLUS>=MINUS){
        STRAND="+"
      }else{
        STRAND="-"
      }
      if(oldSTART>500 && oldEND+500<oldLENGTH && dsDIST>500 && usDIST>500){
        print oldREAD,oldSTART-usDIST,oldSTART,TE":::us",0,STRAND
        print oldREAD,oldEND,oldEND+dsDIST,TE":::ds",0,STRAND
      }

      if($1==oldREAD){
        usEND=oldEND
      }else{
        usEND=0
      }
      PLUS=0
      MINUS=0
      oldREAD=$1
      oldLENGTH=$2
      oldSTART=$3
      oldEND=$4
      TEfract=($9-$8)*100/$7
      TE=$6":"$8"-"$9"::"$5"_"TEfract"%"
      if($5=="+") {
        PLUS+=TEfract
      }else{
        MINUS+=TEfract
      }

    }
  }
}' ${locTMP}mapped-reads_to_TEs.paf >${locTMP}flanking-regions.bed

rm -rf ${locTMP}reads.fa.fa*
awk 'NR % 4 == 1 {sub("@",""); print ">" $1 } NR % 4 == 2 {print $0}'  $INFILE  >${locTMP}reads.fa

ml bedtools/2.27.1-foss-2017a
bedtools getfasta -s -name -fi ${locTMP}reads.fa -bed ${locTMP}flanking-regions.bed -fo ${locTMP}flanking-regions.fa

#---------------------------------------------------------------------------------------------
#map flanking regions to genome
${SINGULARITYdir}minimap2.img -ax map-ont -t $CORES ${TMPdir}ref.mmi ${locTMP}flanking-regions.fa |
	${SINGULARITYdir}samtools.img view -bS - |
	${SINGULARITYdir}samtools.img sort -o ${HUBdir}dm6/flanking-regions.bam -@ $CORES

${SINGULARITYdir}samtools.img index ${HUBdir}dm6/flanking-regions.bam

awk -v FS="\n" -v RS="\n\n" -v OFS="\t" -v ORS="\n\n" '{
  if($1 != "track flanking-regions") print 
}' ${HUBdir}/dm6/trackDb.txt >${HUBdir}/dm6/trackDb.tmp
mv ${HUBdir}/dm6/trackDb.tmp ${HUBdir}/dm6/trackDb.txt

printf "track flanking-regions\ntype bam\nbamColorMode strand\nshowNames on\nmaxWindowToDraw 10000000\nvisibility squish\nbigDataUrl ${HTTP}${GENO}/minTE_${minTEsize}/hub/dm6/flanking-regions.bam\nshortLabel ${GENO}_flanking-regions\nlongLabel ${GENO} upstream and downstream 2kb of TE insertions in reads\nparent flankingRegions-raw\n\n" >>${HUBdir}/dm6/trackDb.txt

###################################################################################################
PROCESSED_TIME=$(echo -e $(date "+%s") "$TIME" | mawk '{ print ($1-$2)/60 }')
echo "mapping TEs to the raw-reads - processing_time=" "${PROCESSED_TIME}" >>"${OPENdir}time-log.txt"

exit
