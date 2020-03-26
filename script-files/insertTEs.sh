#!/bin/bash

#SBATCH --cpus-per-task=20
#SBATCH --mem=20g
#SBATCH -e "%x.e.%j.txt"
#SBATCH -o "%x.o.%j.txt"
#SBATCH --qos=short
#SBATCH --time=1:00:00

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

locTMP=${TMPdir}insert_TEs/
mkdir -p ${locTMP}
echo $locTMP

###################################################################################################
#prepare stuff

#create genome version into which TEs are integrated 
cp $assemblyFASTA ${locTMP}assembly.new.fa

###################################################################################################
#create flanking-region sequences and map to reads
#! remove if statement once done with setup
awk -v OFS="\t" -v locTMP=$locTMP '
{
  if($1=="hic_scaffold_1" && $2 >24301177 && $3<24321186) {
    print $1,$2-2100, $3+2100, $1"_"$2"_"$4,0,"+"
  }
    print $1,$2-2100,$2,$1"_"$2"_"$4":!:US",0,"+" > locTMP "flanking.bed"
    print $1,$3,$3+2100,$1"_"$2"_"$4":!:DS",0,"+" > locTMP "flanking.bed"

}' ${TMPdir}missingTEs.max.bed > ${locTMP}region.bed

rm -rf ${locTMP}assembly.new.fa.fai
bedtools getfasta -fo ${locTMP}region.fa -fi ${locTMP}assembly.new.fa -bed ${locTMP}region.bed -name

bedtools getfasta -fo ${locTMP}flanking.fa -fi ${locTMP}assembly.new.fa -bed ${locTMP}flanking.bed -name

minimap2 -x splice -K 200m -I 1g -N 200 --end-bonus 20 --splice-flank=no -C 0 -t $THREADS $INFILE ${locTMP}region.fa  > ${locTMP}reads_mapped_to_region.paf
exit

###################################################################################################
#loop through missing TEs
#@ cat ${locTMP}region.bed>${locTMP}test.bed
#@ grep hic_scaffold_1_24311181_25 ${locTMP}region.bed > ${locTMP}test.bed
#@ head -n 20 ${locTMP}region.bed > ${locTMP}test.bed

#@ #create directory for assembly-logs
#@ mkdir ${locTMP}logs
#@ mkdir ${locTMP}out-corr
#@ rm -rf ${OPENdir}assembly-log.txt
#@ echo NAME nCONTIG minCONTIG meanCONTIG maxCONTIG okCONTIG | tr ' ' '\t' > ${OPENdir}assembly-log.txt

while read CHR START STOP NAME X STRAND; do
  echo $NAME
  #@ #extract relevant read sections for the current TE
  #@ awk -v OFS="\t" '
  #@ { 
  #@   if($11 > $2+100){
  #@     print $6,$8,$9,$6":::"$8":::"$9,0,"+"
  #@   }
  #@ }'  <(grep $NAME ${locTMP}reads_mapped_to_region.paf) > ${locTMP}read-fragments.bed

  #@ #extract sequence for TE
  #@ bedtools getfasta -fo ${locTMP}reads.fa -fi $INFILE -bed ${locTMP}read-fragments.bed -name

  #@ #assemble reads to contig
  #@ {  
  #@   wtdbg2 -x ont -g 10k -i ${locTMP}/reads.fa -t 16 -fo ${locTMP}wtdbg2-out
  #@   wtpoa -t 16 -i ${locTMP}wtdbg2-out.ctg.lay.gz -fo ${locTMP}dbg.raw.fa
  #@   minimap2 -2 -Q -x map-ont --secondary=no -t $THREADS ${locTMP}dbg.raw.fa ${locTMP}/reads.fa >${locTMP}reads_mapped_wtcbg-contig.paf

  #@   mkdir ${locTMP}out-corr/
  #@   racon -m 8 -x -6 -g -8 -w 500 -t $THREADS ${locTMP}/reads.fa ${locTMP}reads_mapped_wtcbg-contig.paf ${locTMP}dbg.raw.fa >${locTMP}out-corr/${NAME}.fasta
  #@ } &> ${locTMP}logs/${NAME}.log

  #@ #report basic stats
  #@ seqkit stats ${locTMP}out-corr/${NAME}.fasta | \
  #@   awk -v OFS="\t" -v NAME=$NAME '{
  #@     if(NR>1) {
  #@         print NAME,$4,$6,$7,$8
  #@     }
  #@   }' >> ${OPENdir}assembly-log.txt

  #@   #test if both flanking regions contained in a single contig
  #@   grep -A 1 $NAME ${locTMP}flanking.fa > ${locTMP}currFlanking.fa
  #@   minimap2 -2 -Q -x map-ont --secondary=no -t 10 ${locTMP}out-corr/${NAME}.fasta ${locTMP}currFlanking.fa >${locTMP}out-corr/${NAME}.paf

    #reset variable for next round
    OKcontig=
    #test if a contig or scaffold containing both flanking regions exist
    OKcontig=$(awk -v OFS="\t" -v locTMP=$locTMP '
    {  
        if($4-$3 >$2*0.7){
          
          split($1,splitNAME,/:!:/)
          X[$6][splitNAME[2]]=$0
        }
    }
    END{
      for(i in X){

        if("US" in X[i] && "DS" in X[i]){
          OK=i
          nOK+=1
        }
      }
      
      if(nOK == 1){
        print OK
        
      }else{
        print "not exactly 1 contig or scaffold containing both flanking regions" > locTMP "evaluation.log"
      }
    }' ${locTMP}out-corr/${NAME}.paf)



  awk -v OFS="\t" -v OKcontig=$OKcontig -v NAME=$NAME '
  {
    if($1==NAME){
      if(OKcontig!=""){
        print $0,OKcontig
      }else{
        print $0,"not1Contig"
      }
    }else{
      print
    }
  }' ${OPENdir}assembly-log.txt >${locTMP}assembly-log.txt
  mv ${locTMP}assembly-log.txt ${OPENdir}assembly-log.txt


  if [[ ! -z $OKcontig ]]; then 
    echo $NAME
    seqkit grep -r  --line-width 0 -p $OKcontig ${locTMP}out-corr/${NAME}.fasta | 
      #minimap2 -x splice -K 200m -I 1g -N 200 --splice-flank=no -C 0 - $assemblyFASTA | 
      minimap2 -2 -Q -x map-ont --secondary=no -t 10  - $assemblyFASTA |  
      awk -v START=$START -v STOP=$STOP -v CHR=$CHR '
      { 
        if($1 == CHR && $3<START $4>STOP) {
          print
        }
      }' 
  fi
done <${locTMP}test.bed


exit
exit


bedtools getfasta -fo ${locTMP}read-fragments.fa -fi $INFILE -bed ${locTMP}read-fragments.bed -name

###################################################################################################
###################################################################################################
###################################################################################################
###################################################################################################
###################################################################################################


###################################################################################################
PROCESSED_TIME=$(echo -e $(date "+%s") "$TIME" | mawk '{ print ($1-$2)/60 }')
echo "integration of TEs into the genome - processing_time=" "${PROCESSED_TIME}" >>"${OPENdir}time-log.txt"

exit
