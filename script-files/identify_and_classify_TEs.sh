#!/bin/bash

#SBATCH --cpus-per-task=20
#SBATCH --mem=60g
#SBATCH -e "%x.e.%j.txt"
#SBATCH -o "%x.o.%j.txt"
#SBATCH --qos=short
#SBATCH --time=4:00:00

hostname
set -u

###################################################################################################
#extract variables
VARI=$(echo "$1" | sed 's/,/\t/g;s/"//g')
eval "$VARI"

TIME=$(date "+%s")

###################################################################################################
#setup-phase

#create path variables
locTMP=${TMPdir}fill_gaps/

#create directories
mkdir $locTMP

#load tools
source ${SCRIPTdir}tools

#calculate THREADS
THREADS=$(($SLURM_CPUS_PER_TASK * 2))
echo $THREADS
###################################################################################################
#setup-phase

locTMP=${TMPdir}map_TEs_to_reads/
mkdir -p ${locTMP}
echo $locTMP

#@ ###################################################################################################
#@ #identify and characterize TEs in reads

#@ #map to genome with minimap
#@ #?tried ngmlr but it is way to slow to be feasable
#@ minimap2 -ax map-ont --MD --secondary no -t $THREADS $assemblyFASTA $INFILE > ${locTMP}mapped.sam

#@ #sort and output as bam-file
#@ samtools sort -@ $SLURM_CPUS_PER_TASK -O bam -T $locTMP -o ${locTMP}mapped.sort.bam ${locTMP}mapped.sam

#analyze mappings with sniffles
#@ sniffles -n -1  --tmp_file $locTMP/sniffles.tmp -m ${locTMP}mapped.sort.bam -v ${locTMP}output.vcf --genotype	
#-d 10000 -l 100 



#@ ###################################################################################################
#@ #filter insertions for TE content

#@ #create fasta file from VCF 
#@ mawk '{
#@   if($0~"INS" && length($5)>50){
#@     print ">"$3"\n"$5
#@   }
#@ }' ${locTMP}output.vcf > ${locTMP}insertions.fa

#@ nLINES=$(grep ">" ${locTMP}insertions.fa | wc -l )
#@ echo "number of insertions >50nt = $nLINES\n" | tee ${OPENdir}stats.txt

#@ #run repeatmasker over ther insertions
#@ RepeatMasker -dir ${locTMP}repeatmasker -gff -s -nolow -no_is  -xsmall  -e  ncbi  -lib  $TEconsensus -pa  $THREADS ${locTMP}insertions.fa

#@ rmsk2bed < ${locTMP}repeatmasker/insertions.fa.out | cut -f 1-6 > ${locTMP}repeatmasker.out.insertions.bed
#@ awk -v OFS="\t" -v INFILE=${locTMP}repeatmasker.out.insertions.bed -v TMP=$locTMP  '
#@   BEGIN{
#@     while((getline LINE < INFILE) > 0) {
#@       if(LINE !~ "^#"){
#@         #print LINE
#@         split(LINE,splitLINE,/ |\t/)
#@         X[splitLINE[1]]=splitLINE[3]-splitLINE[2]
#@       }
#@     }
#@     print "ID","TElength","InsertionLength" > TMP "TEhist.INS.txt"
#@   }
#@   {
#@     if($0~"INS" && $1!~"^#" && length($5)>50 ){
#@       if($3 in X){
#@         print $3, X[$3], length($5) > TMP "TEhist.INS.txt"
#@       }else{
#@         print $3, 0, length($5) > TMP "TEhist.INS.txt"
#@       }
#@     }
#@   }' < ${locTMP}output.vcf 

#@ Rscript ${SCRIPTdir}plot_TEinsertion_hist.R INPUT=${locTMP}TEhist.INS.txt OPENdir=$OPENdir EXT=INS



#@ #----------------------------------------------------------------
#@ #deletion evaluation 

#@ #create fasta file from VCF 
#@ mawk '{
#@   if($0~"DEL" && length($4)>50){
#@     print ">"$3"\n"$4
#@   }
#@ }' ${locTMP}output.vcf > ${locTMP}deletions.fa

#@ nLINES=$(grep ">" ${locTMP}insertions.fa | wc -l )
#@ echo "number of deletions >50nt = $nLINES\n" | tee ${OPENdir}stats.txt

#@ #run repeatmasker over ther insertions
#@ RepeatMasker -dir ${locTMP}repeatmasker -gff -s -nolow -no_is  -xsmall  -e  ncbi  -lib  $TEconsensus -pa  $THREADS ${locTMP}deletions.fa

#@ rmsk2bed < ${locTMP}repeatmasker/deletions.fa.out | cut -f 1-6 > ${locTMP}repeatmasker.out.deletions.bed
#@ awk -v OFS="\t" -v INFILE=${locTMP}repeatmasker.out.deletions.bed -v TMP=$locTMP  '
#@   BEGIN{
#@     while((getline LINE < INFILE) > 0) {
#@       if(LINE !~ "^#"){
#@         #print LINE
#@         split(LINE,splitLINE,/ |\t/)
#@         X[splitLINE[1]]=splitLINE[3]-splitLINE[2]
#@       }
#@     }
#@     print "ID","TElength","InsertionLength" > TMP "TEhist.DEL.txt"
#@   }
#@   {
#@     if($0~"DEL" && $1!~"^#" && length($4)>50 ){
#@       if($3 in X){
#@         print $3, X[$3], length($4) > TMP "TEhist.DEL.txt"
#@       }else{
#@         print $3, 0, length($4) > TMP "TEhist.DEL.txt"
#@       }
#@     }
#@   }' < ${locTMP}output.vcf 

#@ Rscript ${SCRIPTdir}plot_TEinsertion_hist.R INPUT=${locTMP}TEhist.DEL.txt OPENdir=$OPENdir EXT=DEL


###################################################################################################
#output TE  containing insertions only for insertion script
awk -v OFS="\t" -v INFILE=${locTMP}TEhist.INS.txt -v TMP=$locTMP  '
  BEGIN{
    while((getline LINE < INFILE) > 0) {
      if(LINE !~ "ID"){
        split(LINE,splitLINE,/ |\t/)
        if(splitLINE[2]*100/ splitLINE[3] > 50){
          X[splitLINE[1]]=splitLINE[2]*100/ splitLINE[3]
        }
      }
    }
  }
  {
    if($0~"INS" && $1!~"^#" && length($5)>50 ){
      if($3 in X){
        print 
        n=split($8,splitTAG,/;|=/)
        for(i=1; i<=n; i++){ 
          if(splitTAG[i]~"^END$"){
            ENDcorr=splitTAG[i+1]
          }
        }
        print $1,$2-1,ENDcorr,"INS_"$3,0,"+" > TMP "insertions.bed"
      }
    }
  }' < ${locTMP}output.vcf > ${TMPdir}insertions_to_process.txt

LC_COLLATE=C sort -k1,1 -k2,2n ${locTMP}insertions.bed > ${locTMP}insertions.sort.bed
bedToBigBed ${locTMP}insertions.sort.bed ${TMPdir}chrom.size ${ASSEMBLYhub}${ASSEMBLYversion}/map-TEs/missingTEs.bb
 

#add bam-file to the hub
#remove entries from hub
while [[ -f ${ASSEMBLYhub}wait.txt ]]; do
  sleep 10s
done
#block hub for other processes
touch ${ASSEMBLYhub}wait.txt

awk -v FS="\n" -v RS="\n\n" -v OFS="\t" -v ORS="\n\n" '{
    if($1 !~ "track missingTEs") print
}' ${ASSEMBLYhub}${ASSEMBLYversion}/trackDb.txt >${ASSEMBLYhub}${ASSEMBLYversion}/trackDb.tmp
mv ${ASSEMBLYhub}${ASSEMBLYversion}/trackDb.tmp ${ASSEMBLYhub}${ASSEMBLYversion}/trackDb.txt
  rm -rf ${ASSEMBLYhub}wait.txt

#add track to hub
printf "track missingTEs\ntype bigBed\nshowNames on\nmaxWindowToDraw 10000000\nvisibility pack\nbigDataUrl map-TEs/missingTEs.bb\nshortLabel missingTEs\nlongLabel TEs (>50\% of insertion) not present in the genome\n\n" >>${ASSEMBLYhub}${ASSEMBLYversion}/trackDb.txt
rm -rf ${ASSEMBLYhub}wait.txt

###################################################################################################
###################################################################################################
###################################################################################################
###################################################################################################
###################################################################################################
###################################################################################################


###################################################################################################
PROCESSED_TIME=$(echo -e $(date "+%s") "$TIME" | mawk '{ print ($1-$2)/60 }')
echo "identification and classification of TEs in reads and genome - processing_time=" "${PROCESSED_TIME}" >>"${OPENdir}time-log.txt"

exit
