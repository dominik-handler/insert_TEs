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
echo "$1" | sed 's/,/\n/g;s/"//g'
exit
if [[ $VARI == *"COMPUTING=C"* ]]; then
  echo ${JOB_ID+x} >>"${TMPdir}jobIDs.txt"
fi

TIME=$(date "+%s")

source ${SCRIPTdir}tools

###################################################################################################
#setup-phase

locTMP=${TMPdir}map_TEs_to_reads/
mkdir -p ${locTMP}
echo $locTMP

###################################################################################################
#map reads to assembled genome using minimap2

CORES=$(echo $(($SLURM_CPUS_PER_TASK - 1)))
echo $CORES cores

#@ #---------------------------------------------------------------------------------------------
#@ #create minimap2 index
#@ if [[ ! -f ${locTMP}reads.mmi ]]; then
#@ 	${SINGULARITYdir}minimap2.simg minimap2 -x map-ont -t $CORES  -d ${locTMP}reads.mmi $INFILE
#@ fi
#@ 	${SINGULARITYdir}minimap2.simg minimap2 -x map-ont -t $CORES  -d ${locTMP}TEs.mmi $TEconsensus

#@ #---------------------------------------------------------------------------------------------
#@ #mapping with default settings

#@ ${SINGULARITYdir}minimap2.simg minimap2 -x map-ont -t $CORES ${locTMP}TEs.mmi $INFILE |
#@   sort -k1,1 -k3,3n >${locTMP}mapped-reads_to_TEs.paf

#@ #---------------------------------------------------------------------------------------------
#@ #generate bed-file for flanking regions
#@ mawk -v OFS="\t" -v minTE=$minTE '
#@ {
#@   #filter for minimal TE fragment
#@   if($9-$8 > minTE) {
#@     print
#@   }
#@ }' ${locTMP}mapped-reads_to_TEs.paf  |
#@ awk -v OFS="\t" -v TEgap=$TEgap -v blockSIZE=$blockSIZE '
#@ {
#@   if(NR==1){
#@     oldREAD=$1
#@     oldLENGTH=$2
#@     oldSTART=$3
#@     oldEND=$4
#@     TEfract=($9-$8)*100/$7
#@     TE=$6":"$8"-"$9"::"$5"_"TEfract"%"
#@     usEND=0
#@     if($5=="+") {
#@       PLUS+=TEfract
#@     }else{
#@       MINUS+=TEfract
#@     }
#@   }else{
#@     if($1==oldREAD && $3 <= oldEND+TEgap){
#@       oldEND=$4
#@       TEfract=($9-$8)*100/$7
#@       TE=TE":~:"$6":"$8"-"$9"_"TEfract"%"
#@       if($5=="+") {
#@         PLUS+=TEfract
#@       }else{
#@         MINUS+=TEfract
#@       }
#@     }else{
#@       if(oldSTART-usEND > blockSIZE){
#@         usDIST=blockSIZE
#@       }else{
#@         usDIST=oldSTART-usEND
#@       }
#@       if($1==oldREAD){
#@         if($3-oldEND > blockSIZE){
#@           dsDIST=blockSIZE
#@         }else{
#@           dsDIST=$3-oldEND
#@         }
#@       }else{
#@         if(oldLENGTH-oldEND > blockSIZE){
#@           dsDIST=blockSIZE
#@         }else{
#@           dsDIST=oldLENGTH-oldEND
#@         }

#@       }
#@       if(length(TE)>200){
#@         TE=substr(TE,1,200)
#@       }
#@       if(PLUS>=MINUS){
#@         STRAND="+"
#@       }else{
#@         STRAND="-"
#@       }
#@       if(oldSTART>500 && oldEND+500<oldLENGTH && dsDIST>500 && usDIST>500){
#@         print oldREAD,oldSTART-usDIST,oldSTART,TE":::us",0,STRAND
#@         print oldREAD,oldEND,oldEND+dsDIST,TE":::ds",0,STRAND
#@       }

#@       if($1==oldREAD){
#@         usEND=oldEND
#@       }else{
#@         usEND=0
#@       }
#@       PLUS=0
#@       MINUS=0
#@       oldREAD=$1
#@       oldLENGTH=$2
#@       oldSTART=$3
#@       oldEND=$4
#@       TEfract=($9-$8)*100/$7
#@       TE=$6":"$8"-"$9"::"$5"_"TEfract"%"
#@       if($5=="+") {
#@         PLUS+=TEfract
#@       }else{
#@         MINUS+=TEfract
#@       }

#@     }
#@   }
#@ }' >${locTMP}flanking-regions.bed

#@ rm -rf ${locTMP}reads.fa.fa*
#@ seqkit fq2fa $INFILE  >${locTMP}reads.fa

#@ bedtools getfasta -s -name -fi ${locTMP}reads.fa -bed ${locTMP}flanking-regions.bed -fo ${locTMP}flanking-regions.fa

#@ #---------------------------------------------------------------------------------------------
#@ #map flanking regions to genome
#@ ${SINGULARITYdir}minimap2.simg minimap2 -ax map-ont -t $CORES ${TMPdir}ref.mmi ${locTMP}flanking-regions.fa |
#@ samtools view -bS -F0x900- |
#@ samtools sort -o ${ASSEMBLYhub}${ASSEMBLYversion}/map-TEs/flanking-regions.bam -@ $CORES

#@ samtools index ${ASSEMBLYhub}${ASSEMBLYversion}/map-TEs/flanking-regions.bam

#@ #do not continue until file is unblocked by other process
#@ while [[ -f ${ASSEMBLYhub}wait.txt ]]; do
#@   sleep 10s
#@ done

#@ #block hub for other processes
#@ touch ${ASSEMBLYhub}wait.txt

#@ awk -v FS="\n" -v RS="\n\n" -v OFS="\t" -v ORS="\n\n" '{
#@ if($1 !~ "track flanking-regions") print
#@ }' ${ASSEMBLYhub}${ASSEMBLYversion}/trackDb.txt >${ASSEMBLYhub}${ASSEMBLYversion}/trackDb.tmp
#@ mv ${ASSEMBLYhub}${ASSEMBLYversion}/trackDb.tmp ${ASSEMBLYhub}${ASSEMBLYversion}/trackDb.txt

#@ printf "track flanking-regions\ntype bam\nbamColorMode strand\nshowNames on\nmaxWindowToDraw 10000000\nvisibility squish\nbigDataUrl map-TEs/flanking-regions.bam\nshortLabel flanking-regions\nlongLabel  upstream and downstream 2kb of TE insertions in reads\ngroup map-TEs\n\n" >>${ASSEMBLYhub}${ASSEMBLYversion}/trackDb.txt

#@ rm -rf ${ASSEMBLYhub}wait.txt

#@ #---------------------------------------------------------------------------------------------
#@ #map flanking regions to genome with different settings
#@ ${SINGULARITYdir}minimap2.simg minimap2 -ax map-ont -t $CORES ${TMPdir}ref.mmi ${locTMP}flanking-regions.fa |
#@ samtools view -bS -F0x900- |
#@ samtools sort -o ${ASSEMBLYhub}${ASSEMBLYversion}/map-TEs/flanking-regions_play.bam -@ $CORES

#@ samtools index ${ASSEMBLYhub}${ASSEMBLYversion}/map-TEs/flanking-regions_play.bam

#@ #do not continue until file is unblocked by other process
#@ while [[ -f ${ASSEMBLYhub}wait.txt ]]; do
#@   sleep 10s
#@ done

#@ #block hub for other processes
#@ touch ${ASSEMBLYhub}wait.txt

#@ awk -v FS="\n" -v RS="\n\n" -v OFS="\t" -v ORS="\n\n" '{
#@ if($1 !~ "track flanking-regions") print
#@ }' ${ASSEMBLYhub}${ASSEMBLYversion}/trackDb.txt >${ASSEMBLYhub}${ASSEMBLYversion}/trackDb.tmp
#@ mv ${ASSEMBLYhub}${ASSEMBLYversion}/trackDb.tmp ${ASSEMBLYhub}${ASSEMBLYversion}/trackDb.txt

#@ printf "track flanking-regions\ntype bam\nbamColorMode strand\nshowNames on\nmaxWindowToDraw 10000000\nvisibility squish\nbigDataUrl map-TEs/flanking-regions.bam\nshortLabel flanking-regions\nlongLabel  upstream and downstream 2kb of TE insertions in reads\ngroup map-TEs\n\n" >>${ASSEMBLYhub}${ASSEMBLYversion}/trackDb.txt

#@ rm -rf ${ASSEMBLYhub}wait.txt

#@ #---------------------------------------------------------------------------------------------
#@ #generate reads contiaining the TE and the flanking regions to filter out TEs already contained in the genome

#@ mawk -v OFS="\t" -v minTE=$minTE '
#@ {
#@   #filter for minimal TE fragment
#@   if($9-$8 > minTE) {
#@     print
#@   }
#@ }' ${locTMP}mapped-reads_to_TEs.paf |
#@   awk -v OFS="\t" -v TEgap=$TEgap -v blockSIZE=$blockSIZE '
#@   {
#@     TEsize=$11

#@     #determine dynamic flank-region
#@     if($11>2000){
#@       FLANKsizeUS=2000
#@       FLANKsizeDS=2000
#@     }else{
#@       FLANKsizeUS=$11*2
#@       FLANKsizeDS=$11*2
#@     }
#@     #test if flanking regions extends beyond the start of the read
#@     if($3-FLANKsizeUS<0){
#@       FLANKsizeUS=$3
#@     }
#@     #test if flanking region extends beyond the end of the read
#@     if($4+FLANKsizeDS > $2){
#@       FLANKsizeDS=$2-$4
#@     }
#@     if(FLANKsizeUS >400 && FLANKsizeDS>400){
#@       print $1,$3-FLANKsizeUS,$4+FLANKsizeDS,$1":!:PosInRead="$3"-"$4":!:FLANKsizeUS="FLANKsizeUS":!:FLANKsizeDS="FLANKsizeDS":!:",0,$5
#@     }
#@   }' >${locTMP}TEfragments.bed

#@ bedtools getfasta -s -name -fi ${locTMP}reads.fa -bed ${locTMP}TEfragments.bed -fo ${locTMP}TEfragments.fa

#@ #map TEfratments back to the genome not allowing secondarry mappings
#@ minimap2 -x map-ont -t $CORES --secondary=no ${TMPdir}ref.mmi ${locTMP}TEfragments.fa >${locTMP}mapped_TEfragments.paf

#@ #split reads with or with out the TE present in the genome
#@ awk -v OFS="\t" -v TMP=$locTMP '
#@ {
#@   if($2-$11<$2/10){
#@     print > TMP "TEpresent.paf"
#@   }else{
#@     print > TMP "noTEpresent.paf"
#@   }
#@ }' ${locTMP}mapped_TEfragments.paf

#@ #filter alternative mapping locations from the noTEpresent file for TEfragments classified as TEpresent
#@ awk -v OFS="\t" -v TEpresent=${locTMP}TEpresent.paf '
#@ BEGIN{      \
#@   while((getline LINE < TEpresent) > 0) {
#@     split(LINE, splitLINE,/\t| /)
#@     PRESENT[splitLINE[1]]=LINE
#@   }
#@ }
#@ {
#@   if($1 in PRESENT){
#@     x=a
#@   }else{
#@     print
#@   } 
#@ }' ${locTMP}noTEpresent.paf >${locTMP}noTEpresent.filtered.paf

#@ #generate bed file for the flanking regions of TEfragments not present in the genome
#@ awk -v OFS="\t" '
#@ {
#@   split($1,splitREAD,/:!:/)
#@   split(splitREAD[2],splitCOORD,/=|-/)
#@   split(splitREAD[3],splitFLANKus,/=/)
#@   split(splitREAD[4],splitFLANKds,/=/)

#@   print splitREAD[1],splitCOORD[2]-splitFLANKus[2],splitCOORD[2],"US",0,$5
#@   print splitREAD[1],splitCOORD[3],splitCOORD[3]+splitFLANKds[2],"DS",0,$5
#@ }' ${locTMP}noTEpresent.filtered.paf >${locTMP}noTEpresent.filtered.bed

#@ bedtools getfasta -s -name -fi ${locTMP}reads.fa -bed ${locTMP}noTEpresent.filtered.bed -fo ${locTMP}noTEpresent.filtered.fa

#@ minimap2 -ax map-ont -t $CORES --secondary=no ${TMPdir}ref.mmi ${locTMP}noTEpresent.filtered.fa |
#@   samtools view -bS |
#@   samtools sort -o ${ASSEMBLYhub}${ASSEMBLYversion}/map-TEs/mapped_noTEpresent.filtered.bam -@ $CORES

#@ samtools index ${ASSEMBLYhub}${ASSEMBLYversion}/map-TEs/mapped_noTEpresent.filtered.bam

#@ #do not continue until file is unblocked by other process
#@ while [[ -f ${ASSEMBLYhub}wait.txt ]]; do
#@   sleep 10s
#@ done

#@ #block hub for other processes
#@ touch ${ASSEMBLYhub}wait.txt

#@ awk -v FS="\n" -v RS="\n\n" -v OFS="\t" -v ORS="\n\n" '{
#@ if($1 !~ "track noTEpresent") print
#@ }' ${ASSEMBLYhub}${ASSEMBLYversion}/trackDb.txt >${ASSEMBLYhub}${ASSEMBLYversion}/trackDb.tmp
#@ mv ${ASSEMBLYhub}${ASSEMBLYversion}/trackDb.tmp ${ASSEMBLYhub}${ASSEMBLYversion}/trackDb.txt

#@ printf "track noTEpresent_flanking-regions\ntype bam\nbamColorMode strand\nshowNames on\nmaxWindowToDraw 10000000\nvisibility squish\nbigDataUrl map-TEs/mapped_noTEpresent.filtered.bam\nshortLabel noTEpresent_flanking-regions\nlongLabel  upstream and downstream 2kb of TE insertions in reads filtered for TEs present in the genome\ngroup map-TEs\n\n" >>${ASSEMBLYhub}${ASSEMBLYversion}/trackDb.txt

#@ rm -rf ${ASSEMBLYhub}wait.txt



###################################################################################################
#filter end-peaks for TE overlapping ones

 awk -v OFS="\t" '
 {
   if($4 > 15){
     print
   }
 }' ${TMPdir}map_reads/coverage-fraction.bg > ${locTMP}coverage-fraction.filtered.bg

  bedtools bamtobed -i ${ASSEMBLYhub}${ASSEMBLYversion}/map-TEs/mapped_noTEpresent.filtered.bam | head


 exit
###################################################################################################
PROCESSED_TIME=$(echo -e $(date "+%s") "$TIME" | mawk '{ print ($1-$2)/60 }')
echo "mapping TEs to the raw-reads - processing_time=" "${PROCESSED_TIME}" >>"${OPENdir}time-log.txt"

exit
