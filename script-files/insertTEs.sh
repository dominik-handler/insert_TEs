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

#@ ###################################################################################################
#@ #create flanking-region sequences and map to reads
#@ #! remove if statement once done with setup
#@ awk -v OFS="\t" -v locTMP=$locTMP '
#@ {
#@   #if($1=="hic_scaffold_1" && $2 >24301177 && $3<24321186) {
#@     print $1,$2-2100, $3+2100, $1"_"$2"_"$4,0,"+"
#@   #}
#@     print $1,$2-2100,$2,$1"_"$2"_"$4":!:US",0,"+" > locTMP "flanking.bed"
#@     print $1,$3,$3+2100,$1"_"$2"_"$4":!:DS",0,"+" > locTMP "flanking.bed"

#@ }' ${TMPdir}missingTEs.max.bed > ${locTMP}region.bed


#@ rm -rf ${locTMP}assembly.new.fa.fai
#@ bedtools getfasta -fo ${locTMP}region.fa -fi ${locTMP}assembly.new.fa -bed ${locTMP}region.bed -name

#@ bedtools getfasta -fo ${locTMP}flanking.fa -fi ${locTMP}assembly.new.fa -bed ${locTMP}flanking.bed -name
#@ minimap2 -x splice -K 200m -I 1g -N 200 --end-bonus 20 --splice-flank=no -C 0 -t $THREADS $INFILE ${locTMP}region.fa  > ${locTMP}reads_mapped_to_region.paf


###################################################################################################
#loop through missing TEs
cat ${locTMP}region.bed>${locTMP}test.bed
#@ grep hic_scaffold_1_24311181_25 ${locTMP}region.bed > ${locTMP}test.bed
#@ head -n 40 ${locTMP}region.bed > ${locTMP}test.bed

#create directory for assembly-logs
mkdir ${locTMP}logs
mkdir ${locTMP}out-corr
rm -rf ${OPENdir}assembly-log.txt
echo NAME nCONTIG minCONTIG meanCONTIG maxCONTIG okCONTIG contigStatus sizeGenome sizeInsert sizeAdded insertSTATUS newCOORD| tr ' ' '\t' > ${OPENdir}assembly-log.txt

SWITCH=1
while read CHR START STOP NAME X STRAND; do

  if [[ $SWITCH -eq 1 || $CHR != $oldCHR ]]; then 
    oldCHR=$CHR
    correctCOORD=0
    SWITCH=2
  fi


  echo $NAME
  #extract relevant read sections for the current TE
  awk -v OFS="\t" '
  { 
    if($11 > $2+100){
      print $6,$8,$9,$6":::"$8":::"$9,0,"+"
    }
  }'  <(grep $NAME ${locTMP}reads_mapped_to_region.paf) > ${locTMP}read-fragments.bed

  #extract sequence for TE
  bedtools getfasta -fo ${locTMP}reads.fa -fi $INFILE -bed ${locTMP}read-fragments.bed -name

  #assemble reads to contig
  {  

    #-k 10 -p 0 --no-read-clip --no-chainning-clip -e 1 -R -A -l 500 -AS 1 -L 1000 --aln-dovetail  -
    wtdbg2 -x ont -g 10k -i ${locTMP}/reads.fa --no-read-clip --no-chainning-clip -L 1000 -R -S 1 -A -l 1024 -t $THREADS -fo ${locTMP}wtdbg2-out
    wtpoa -t $THREADS -i ${locTMP}wtdbg2-out.ctg.lay.gz -fo ${locTMP}dbg.raw.fa
    minimap2 -2 -Q -x map-ont --secondary=no -t $THREADS ${locTMP}dbg.raw.fa ${locTMP}/reads.fa >${locTMP}reads_mapped_wtcbg-contig.paf 2>/dev/null

    mkdir ${locTMP}out-corr/
    racon -m 8 -x -6 -g -8 -w 500 -t $THREADS ${locTMP}/reads.fa ${locTMP}reads_mapped_wtcbg-contig.paf ${locTMP}dbg.raw.fa >${locTMP}out-corr/${NAME}.fasta
  } &> ${locTMP}logs/${NAME}.log

    #test if both flanking regions contained in a single contig
    grep -A 1 $NAME ${locTMP}flanking.fa > ${locTMP}currFlanking.fa
    minimap2 -2 -Q -x map-ont --secondary=no -t $THREADS ${locTMP}out-corr/${NAME}.fasta ${locTMP}currFlanking.fa >${locTMP}out-corr/${NAME}.paf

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
        split(X[i]["US"],splitSTART,/\t/)
        split(X[i]["DS"],splitSTOP,/\t/)
        if(splitSTART[5]=="+"){
          print OK, splitSTART[8],splitSTOP[9],splitSTOP[9]-splitSTART[8],0,splitSTART[5] > locTMP "ctg.bed"
          print OK, splitSTART[8],splitSTART[9],"US",0,splitSTART[5] > locTMP "ctg.flank.bed"
          print OK, splitSTOP[8],splitSTOP[9],"DS",0,splitSTART[5] > locTMP "ctg.flank.bed"
        }else{
          print OK,splitSTOP[8],splitSTART[9],splitSTART[9]-splitSTOP[8],0,splitSTART[5] > locTMP "ctg.bed"
          print OK, splitSTART[8],splitSTART[9],"US",0,splitSTART[5] > locTMP "ctg.flank.bed"
          print OK, splitSTOP[8],splitSTOP[9],"DS",0,splitSTART[5] > locTMP "ctg.flank.bed"
        }

      }else{
        print "not exactly 1 contig or scaffold containing both flanking regions" > locTMP "evaluation.log"
      }
    }' ${locTMP}out-corr/${NAME}.paf)

  if [[ ! -z $OKcontig ]]; then 
    #reset the error file
    rm -rf ${locTMP}error.txt
    touch ${locTMP}error.txt

    #get 
    rm -rf ${locTMP}out-corr/${NAME}.fasta.fai
    bedtools getfasta -tab -fi ${locTMP}out-corr/${NAME}.fasta -s -bed ${locTMP}ctg.bed | cut -f 2 > ${locTMP}out-corr/${NAME}.insert.fa 
    bedtools getfasta -fo ${locTMP}out-corr/${NAME}.flank.fa -fi ${locTMP}out-corr/${NAME}.fasta -s -bed ${locTMP}ctg.flank.bed -name

    minimap2 -2 -Q -x map-ont --secondary=no -t $THREADS  ${locTMP}assembly.new.fa ${locTMP}out-corr/${NAME}.flank.fa | 
      awk -v OFS="\t" -v regionSTART=$START -v regionSTOP=$STOP -v CHR=$CHR -v locTMP=$locTMP -v correctCOORD=$correctCOORD '
      {
        if($4-$3 > $2*0.9 ){
          if($8>regionSTART+correctCOORD && $9<regionSTOP+correctCOORD){
            n+=1
            if($1~"US"){
              START=$8
            }else{
              STOP=$9
            }
          }else{
            print "mapFlankOutside" > locTMP "error.txt"
          }
        }else{
          print "mapFlankShort" > locTMP "error.txt"
        }
      }
      END{
        if(n==2){
          print CHR,START,STOP
        }else{
          if(n>2){
            print "mapFlankMany" > locTMP "error.txt"
          }
        }
      }' > ${locTMP}replace-region.bed


    SIZEgenome=$(awk '{ print $3-$2}' ${locTMP}replace-region.bed)
    SIZEinsert=$(awk '{ print $3-$2}' ${locTMP}ctg.bed)
    REPLACEcoord=$(awk -v SIZEinsert=$SIZEinsert -v SIZEgenome=$SIZEgenome '{ print $1":"$2"-"$3+SIZEinsert-SIZEgenome}' ${locTMP}replace-region.bed)
    ERROR=""
    ERROR=$(cat ${locTMP}error.txt | sort | uniq)

    if [[  -z $ERROR ]]; then 
      rm -rf ${locTMP}assembly.new.fa.fai
      rm -rf 
      bedtools getfasta -tab  -fi ${locTMP}assembly.new.fa -s -bed ${locTMP}replace-region.bed | cut -f 2 > ${locTMP}out-corr/${NAME}.replace.fa

      REPLACE=$(cat ${locTMP}out-corr/${NAME}.replace.fa)
      INSERT=$(cat ${locTMP}out-corr/${NAME}.insert.fa)

      nREPLACE=$(grep -o $REPLACE ${locTMP}assembly.new.fa | wc -l)

      if [[ $nREPLACE == 1 ]]; then
        sed -i "s/$REPLACE/$INSERT/"  ${locTMP}assembly.new.fa

        correctCOORD=$(( $correctCOORD + $SIZEinsert - $SIZEgenome))
        echo $correctCOORD
        
      fi
    fi
  fi

  #report basic stats
  seqkit stats ${locTMP}out-corr/${NAME}.fasta | \
    awk -v OFS="\t" -v NAME=$NAME -v OKcontig=$OKcontig -v ERROR=$ERROR -v SIZEgenome=$SIZEgenome -v SIZEinsert=$SIZEinsert -v nREPLACE=$nREPLACE -v REPLACEcoord=$REPLACEcoord  '{
      if(NR>1) {
        if(OKcontig!=""){
          A=OKcontig

          if(ERROR!=""){
            B=ERROR
          }else{
            B="OK"
            C=SIZEgenome
            D=SIZEinsert
            E=SIZEinsert-SIZEgenome

            if(nREPLACE==1){
              F="OK"
              G=REPLACEcoord
            }else{
              if(nREPLACE>1){
                F="multiReplace"
              }else{
                F="replaceNotFound"
              }
            }
          }
        }else{
          A="not1Contig"
        }

        print NAME,$4,$6,$7,$8,A,B,C,D,E,F,G
      }
    }' | tee -a ${OPENdir}assembly-log.txt
exit
  OKcontig=
  ERROR=
  SIZEgenome=
  SIZEinsert=
  nREPLACE=
  REPLACEcoord=

done <${locTMP}test.bed


cp ${locTMP}assembly.new.fa ${OPENdir}assembly.TEfilled.fa

###################################################################################################
###################################################################################################
###################################################################################################
###################################################################################################
###################################################################################################


###################################################################################################
PROCESSED_TIME=$(echo -e $(date "+%s") "$TIME" | mawk '{ print ($1-$2)/60 }')
echo "integration of TEs into the genome - processing_time=" "${PROCESSED_TIME}" >>"${OPENdir}time-log.txt"

exit
