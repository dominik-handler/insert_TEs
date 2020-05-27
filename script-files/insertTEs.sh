#!/bin/bash

#SBATCH --cpus-per-task=20
#SBATCH --mem=20g
#SBATCH -e "%x.e.%j.txt"
#SBATCH -o "%x.o.%j.txt"
#SBATCH --qos=short
#SBATCH --time=8:00:00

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

FLANKsize=3500

#! remove if statement once done with setup
awk -v OFS="\t" -v locTMP=$locTMP -v chrSIZE=${TMPdir}chrom.size -v FLANKsize=$FLANKsize '
BEGIN{
  while((getline LINE < chrSIZE) > 0) {
    split(LINE,splitLINE,/ |\t/)
    X[splitLINE[1]]=splitLINE[2]
  }
}
{
    if($2>FLANKsize && $3+FLANKsize < X[$1]){
      #if($1=="hic_scaffold_1" && $2 >24301177 && $3<24321186) {
        print $1,$2-FLANKsize, $3+FLANKsize, $1"_"$2"_"$4,0,"+"
      #}
        print $1,$2-FLANKsize,$2,$1"_"$2"_"$4":!:US",0,"+" > locTMP "flanking.bed"
        print $1,$3,$3+FLANKsize,$1"_"$2"_"$4":!:DS",0,"+" > locTMP "flanking.bed"
  }
}' ${TMPdir}missingTEs.max.bed >${locTMP}region.bed

rm -rf ${locTMP}assembly.new.fa.fai
bedtools getfasta -fo ${locTMP}region.fa -fi ${locTMP}assembly.new.fa -bed ${locTMP}region.bed -name

bedtools getfasta -fo ${locTMP}flanking.fa -fi ${locTMP}assembly.new.fa -bed ${locTMP}flanking.bed -name
minimap2 -2 -x splice -K 200m -I 1g -N 200 --end-bonus 20 --splice-flank=no -C 0 -t $THREADS $INFILE ${locTMP}region.fa >${locTMP}reads_mapped_to_region.paf

###################################################################################################
#loop through missing TEs
cat ${locTMP}region.bed >${locTMP}test.bed
#@ grep -B 2 hic_scaffold_1_2905305_7443 ${locTMP}region.bed > ${locTMP}test.bed
#@ head -n 4 ${locTMP}region.bed > ${locTMP}test.bed

#create directory for assembly-logs
mkdir ${locTMP}logs
mkdir ${locTMP}out-corr
rm -rf ${OPENdir}assembly-log.txt
echo NAME gapCOORD nREADs minREAD meanREAD maxREAD okCONTIG nCONTIG minCONTIG meanCONTIG maxCONTIG contigStatus INSERTcorrectSTART INSERTcorrectEND sizeGenome sizeInsert sizeAdded ReplacedLengthGENOME CORRlengthCalc newCOORD | tr ' ' '\t' >${OPENdir}assembly-log.txt

SWITCH=1
OKcontig=
ERROR=
SIZEgenome=
SIZEinsert=
nREPLACE=
REPLACEDcoord=
INSERTcorrectSTART=
INSERTcorrectEND=
CORR=
correctCOORD=

while read CHR START STOP NAME X STRAND; do

  if [[ $SWITCH -eq 1 || $CHR != $oldCHR ]]; then
    oldCHR=$CHR
    correctCOORD=0
    SWITCH=2
  fi

  corrGAPstart=$(( $START + $correctCOORD - 100 ))
  corrGAPstop=$(( $STOP + $correctCOORD + 100 ))
 
  corrGAPcoord=${CHR}:${corrGAPstart}-${corrGAPstop}

  echo $NAME
  #extract relevant read sections for the current TE
  awk -v OFS="\t" '
  { 
    if($11 > $2+100 && $9-$8-$4-$3>250 ){
      print $6,$8,$9,$6":::"$8":::"$9,0,"+"
    }
  }' <(grep $NAME ${locTMP}reads_mapped_to_region.paf) >${locTMP}read-fragments.bed

  #extract sequence for TE and get statistics
  bedtools getfasta -fo ${locTMP}reads.fa -fi $INFILE -bed ${locTMP}read-fragments.bed -name
  seqkit stats -ab -T ${locTMP}reads.fa > ${locTMP}read-stats.txt
  nREAD=$(tail -n 1 ${locTMP}read-stats.txt | cut -f 4)
  minREAD=$(tail -n 1 ${locTMP}read-stats.txt | cut -f 6)
  meanREAD=$(tail -n 1 ${locTMP}read-stats.txt | cut -f 7)
  maxREAD=$(tail -n 1 ${locTMP}read-stats.txt | cut -f 8)

  #assemble reads to contig
  {
    #-k 10 -p 0 --no-read-clip --no-chainning-clip -e 1 -R -A -l 500 -AS 1 -L 1000 --aln-dovetail  -
    wtdbg2 -x ont -g 10k -i ${locTMP}/reads.fa --no-read-clip --no-chainning-clip -L 1000 -R -S 1 -A -l 1024 -t $THREADS -fo ${locTMP}wtdbg2-out
    wtpoa -t $THREADS -i ${locTMP}wtdbg2-out.ctg.lay.gz -fo ${locTMP}dbg.raw.fa
    minimap2 -2 -Q -x map-ont --secondary=no -t $THREADS ${locTMP}dbg.raw.fa ${locTMP}/reads.fa >${locTMP}reads_mapped_wtcbg-contig.paf 2>/dev/null

    mkdir ${locTMP}out-corr/
    racon -m 8 -x -6 -g -8 -w 500 -t $THREADS ${locTMP}/reads.fa ${locTMP}reads_mapped_wtcbg-contig.paf ${locTMP}dbg.raw.fa >${locTMP}out-corr/${NAME}.fasta
  } &>${locTMP}logs/${NAME}.log

  #test if both flanking regions contained in a single contig
  grep -A 1 $NAME ${locTMP}flanking.fa >${locTMP}currFlanking.fa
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
    bedtools getfasta -tab -fi ${locTMP}out-corr/${NAME}.fasta -s -bed ${locTMP}ctg.bed | cut -f 2 >${locTMP}out-corr/${NAME}.insert.fa
    bedtools getfasta -fo ${locTMP}out-corr/${NAME}.flank.fa -fi ${locTMP}out-corr/${NAME}.fasta -s -bed ${locTMP}ctg.flank.bed -name

    minimap2 -2 -Q -x map-ont --secondary=no -t $THREADS ${locTMP}assembly.new.fa ${locTMP}out-corr/${NAME}.flank.fa >${locTMP}flank_to_assembly.paf

    echo START=$START STOP=$STOP CORR=$correctCOORD

    awk -v OFS="\t" -v regionSTART=$START -v regionSTOP=$STOP -v CHR=$CHR -v locTMP=$locTMP -v correctCOORD=$correctCOORD -v OKcontig=$OKcontig '
      {
        if($4-$3 > $2*0.9 ){
          if($8>=regionSTART+correctCOORD && $9<=regionSTOP+correctCOORD){
            n+=1
            if($1~"US"){
              START=$8
              ctgSTART=0+$3
            }else{
              STOP=$9
              ctgEND=$2-$4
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
          print ctgSTART,ctgEND > locTMP "ctg-bounds.bed"
        }else{
          if(n>2){
            print "mapFlankMany" > locTMP "error.txt"
          }
        }
      }' ${locTMP}flank_to_assembly.paf >${locTMP}replace-region.bed

    INSERT=$(cat ${locTMP}out-corr/${NAME}.insert.fa)
    INSERTlength=$(echo $INSERT | awk '{print length($1)}')
    INSERTcorrectSTART=$(cat ${locTMP}ctg-bounds.bed | cut -f 1)
    INSERTcorrectEND=$(cat ${locTMP}ctg-bounds.bed | cut -f 2)

    REPLACEchr=$(cat ${locTMP}replace-region.bed | cut -f 1)
    REPLACEstart=$(cat ${locTMP}replace-region.bed | cut -f 2)
    REPLACEend=$(cat ${locTMP}replace-region.bed | cut -f 3)

    SIZEgenome=$(awk '{ print $3-$2}' ${locTMP}replace-region.bed)
    SIZEinsert=$(awk -v INSERTcorrectSTART=$INSERTcorrectSTART -v INSERTcorrectEND=$INSERTcorrectEND '{ print $3-$2-INSERTcorrectSTART-INSERTcorrectEND}' ${locTMP}ctg.bed)

    ERROR=""
    ERROR=$(cat ${locTMP}error.txt | sort | uniq)

    if [[ -z $ERROR ]]; then
      rm -rf ${locTMP}assembly.new.fa.fai
      seqkit fx2tab ${locTMP}assembly.new.fa |
        awk -v OFS="\t" -v REPLACEchr=$REPLACEchr -v REPLACEstart=$REPLACEstart -v REPLACEend=$REPLACEend -v INSERT=$INSERT -v INSERTcorrectSTART=$INSERTcorrectSTART -v INSERTcorrectEND=$INSERTcorrectEND '{
          if($1==REPLACEchr){
            REPLACE=substr($2,1,REPLACEstart)substr(INSERT,INSERTcorrectSTART+1,length(INSERT)-INSERTcorrectSTART-INSERTcorrectEND)substr($2,REPLACEend+1,length($2))
            $2=REPLACE
          }
          print
        }' |
        seqkit tab2fx --line-width 0 >${locTMP}assembly.new.fa.tmp

      oldLENGTH=$(seqkit fx2tab --length --name ${locTMP}assembly.new.fa | grep -w $CHR | awk '{print $NF}')
      newLENGTH=$(seqkit fx2tab --length --name ${locTMP}assembly.new.fa.tmp | grep -w $CHR | awk '{print $NF}')

      bedtools getfasta -tab -fi ${locTMP}assembly.new.fa -s -bed ${locTMP}replace-region.bed | cut -f 2 >${locTMP}out-corr/${NAME}.replace.fa

      REPLACE=$(cat ${locTMP}out-corr/${NAME}.replace.fa)
      INSERT=$(cat ${locTMP}out-corr/${NAME}.insert.fa)
      echo $newLENGTH - $oldLENGTH

      nREPLACE=$(($newLENGTH - $oldLENGTH))
      CORR=$(($INSERTlength - $INSERTcorrectSTART - $INSERTcorrectEND - ($REPLACEend - $REPLACEstart)))
      correctCOORD=$(($correctCOORD + $CORR))
      echo correctCOORD=$correctCOORD CORR=$CORR nREPLACE=$nREPLACE
      REPLACEDcoord=$(awk -v REPLACEstart=$REPLACEstart -v REPLACEend=$REPLACEend -v CORR=$CORR '{ print $1":"REPLACEstart"-"REPLACEend+CORR }' ${locTMP}replace-region.bed)

      mv ${locTMP}assembly.new.fa.tmp ${locTMP}assembly.new.fa
    fi
  fi

  #report basic stats
  seqkit stats ${locTMP}out-corr/${NAME}.fasta |
    awk -v OFS="\t" -v NAME=$NAME -v corrGAPcoord=$corrGAPcoord -v OKcontig=$OKcontig -v ERROR=$ERROR -v SIZEgenome=$SIZEgenome -v SIZEinsert=$SIZEinsert -v nREPLACE=$nREPLACE -v REPLACEDcoord=$REPLACEDcoord -v INSERTcorrectSTART=$INSERTcorrectSTART -v INSERTcorrectEND=$INSERTcorrectEND -v CORR=$CORR -v nREAD=$nREAD -v minREAD=$minREAD -v maxREAD=$maxREAD -v meanREAD=$meanREAD '{
      if(NR>1) {
        if($4==0){
          minCONTIG=0
          meanCONTIG=0
          maxCONTIG=0
        }else{
          minCONTIG=$6
          meanCONTIG=$7
          maxCONTIG=$8

        }
        if(OKcontig!=""){
          A=OKcontig

          if(ERROR!=""){
            B=ERROR
          }else{
            B="OK"
            SIZE=SIZEinsert-SIZEgenome
          }
        }else{
          if($4==0){
            A="noAssembly"
          }else{
            A="not1Contig"
          }
        }

        print NAME,corrGAPcoord,nREAD,minREAD,meanREAD,maxREAD,A,$4,minCONTIG,meanCONTIG,maxCONTIG,B,INSERTcorrectSTART,INSERTcorrectEND,SIZEgenome,SIZEinsert,SIZE,nREPLACE,CORR,REPLACEDcoord

        SIZE=""
      }
    }' | tee -a ${OPENdir}assembly-log.txt

  OKcontig=
  ERROR=
  SIZEgenome=
  SIZEinsert=
  nREPLACE=
  REPLACEDcoord=
  CORR=
  INSERTcorrectSTART=
  INSERTcorrectEND=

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
