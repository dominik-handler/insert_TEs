#!/bin/bash

#SBATCH --cpus-per-task=4
#SBATCH --mem=6g
#SBATCH -e "%x.e.%j.%A-%a.txt"
#SBATCH -o "%x.o.%j.%A-%a.txt"
#SBATCH --qos=rapid
#SBATCH --time=0:30:00

hostname
set -u

###################################################################################################
#extract variables
VARI=$(echo "$1" | sed 's/,/\t/g;s/"//g')
eval "$VARI"

TIME=$(date "+%s")

###################################################################################################
#setup-phase

#load tools
source ${SCRIPTdir}tools

#calculate THREADS
THREADS=$(($SLURM_CPUS_PER_TASK * 2))
echo $THREADS
###################################################################################################
#setup-phase

locTMP=${TMPdir}insert_TEs//$SLURM_ARRAY_TASK_ID/
mkdir -p ${locTMP}
echo $locTMP

#extract sniffles record
VCFline=$(sed -n ${SLURM_ARRAY_TASK_ID}p ${TMPdir}insertions_to_process.txt)


###################################################################################################
#prepare stuff

#initiate log for current variant
nLOG=1
VARIANTid=$(echo $VCFline | tr ' ' '\t' | cut -f 3 )
echo ${nLOG}:-:JOBid=$SLURM_ARRAY_TASK_ID > ${locTMP}log.txt
nLOG=$(( nLOG + 1 ))
echo ${nLOG}:-:VARIANTid=$VARIANTid >> ${locTMP}log.txt
nLOG=$(( nLOG + 1 ))
CHR=$(echo $VCFline |  tr ' ' '\t' | cut -f 1 )
echo ${nLOG}:-:CHR=$CHR >> ${locTMP}log.txt
nLOG=$(( nLOG + 1 ))
START=$(echo $VCFline |  tr ' ' '\t' | cut -f 2 )
echo ${nLOG}:-:START=$START >> ${locTMP}log.txt
nLOG=$(( nLOG + 1 ))
#get read IDs from the SVC line
ENDpos=$( echo $VCFline | awk -v OFS="\t" -v TMPdir=$locTMP '{
  n=split($8,splitTAG,/;|=/)
  for(i=1; i<=n; i++){ 
    if(splitTAG[i]~"^RNAMES$"){
      gsub(",","\n",splitTAG[i+1])
      print splitTAG[i+1] > TMPdir "readIDs.txt"
    }
    if(splitTAG[i]~"^END$"){
      print splitTAG[i+1]
    }
  }
  print ">"$3"\n"$5 > TMPdir "insertion.fa"
}' )
echo ${nLOG}:-:END=$ENDpos >> ${locTMP}log.txt
nLOG=$(( nLOG + 1 ))

INSlength=$(echo $VCFline | awk '{ print length($5)}')
echo ${nLOG}:-:INSERTION_length=$INSlength >> ${locTMP}log.txt
nLOG=$(( nLOG + 1 ))
VARseq=$(echo $VCFline | tr ' ' '\t' | cut -f 5 )
echo ${nLOG}:-:INSERTION_sequence=$VARseq >> ${locTMP}log.txt
nLOG=$(( nLOG + 1 ))


#-----------------------e---------------------------------------------------------------------------
#extract reads


#report variant supporting read number and IDs
nREADS=$(cat ${locTMP}readIDs.txt | wc -l)
readIDs=$(cat ${locTMP}readIDs.txt | tr '\n' ',')
echo ${nLOG}:-:READs_number=$nREADS >> ${locTMP}log.txt 
nLOG=$(( nLOG + 1 ))
echo ${nLOG}:-:READs_IDs=$readIDs >> ${locTMP}log.txt
nLOG=$(( nLOG + 1 ))

#extract reads from input fasta 
seqkit grep --line-width 0 -r -f ${locTMP}readIDs.txt $INFILE > ${locTMP}reads.fa

#determine number of variant supporting reads found in fasta
nreadsFOUND=$(seqkit fx2tab ${locTMP}reads.fa | wc -l)
echo ${nLOG}:-:READs_found=$nreadsFOUND >> ${locTMP}log.txt
nLOG=$(( nLOG + 1 ))


###################################################################################################
#assemble reads to contig

{
  #-k 10 -p 0 --no-read-clip --no-chainning-clip -e 1 -R -A -l 500 -AS 1 -L 1000 --aln-dovetail  -
  wtdbg2 -x ont -g 30k -i ${locTMP}/reads.fa -L 5000 -R -S 1 -A -l 1024 -t $THREADS -fo ${locTMP}wtdbg2-out
  wtpoa -t $THREADS -i ${locTMP}wtdbg2-out.ctg.lay.gz -fo ${locTMP}dbg.raw.fa
  
  minimap2 -2 -Q -x map-ont --secondary=no -t $THREADS ${locTMP}dbg.raw.fa ${locTMP}/reads.fa >${locTMP}reads_mapped_wtcbg-contig.paf 2>/dev/null
  racon -m 8 -x -6 -g -8 -w 500 -t $THREADS ${locTMP}/reads.fa ${locTMP}reads_mapped_wtcbg-contig.paf ${locTMP}dbg.raw.fa >${locTMP}out-corr.fasta
} 2>&1 | tee ${locTMP}assembly.log

#determine the number of assembled contigs
nCONTIG=$(seqkit fx2tab ${locTMP}out-corr.fasta | wc -l )
echo ${nLOG}:-:CONTIG_number=$nCONTIG >> ${locTMP}log.txt
nLOG=$(( nLOG + 1 ))
if [[ $nCONTIG -lt 1 ]]; then
  echo 0:-:STATUS=noContigAssembled >> ${locTMP}log.txt
  exit
fi

###################################################################################################
#determine position of insert within the contigs and generate flanking sequences
##test if insert only contained in one contig

#align the insertion to the contig
minimap2 -x map-ont --secondary=no -t $THREADS ${locTMP}out-corr.fasta ${locTMP}insertion.fa > ${locTMP}insertion.mapped.paf

#evaluate the number of insertion mappings in the contig
nINSERTIOonCONTIG=$(cat ${locTMP}insertion.mapped.paf | wc -l )
echo ${nLOG}:-:CONIG_number-insertions=$nINSERTIOonCONTIG >> ${locTMP}log.txt
nLOG=$(( nLOG + 1 ))

if [[ $nINSERTIOonCONTIG -gt 1 ]]; then
  mv ${locTMP}insertion.mapped.paf ${locTMP}insertion.mapped.multi.paf
  sort -k6,6 -k8,8n ${locTMP}insertion.mapped.multi.paf | 
  awk -v OFS="\t" '{
    if(NR==1){
      CHR=$6
      INSstart=$3
      INSend=$4
      CTGstart=$8
      CTGend=$9
    }else{
      if($6==CHR && CTGend > $8){
        $8=CTGstart
        print $0
      }
    }
  }' >${locTMP}insertion.mapped.paf
fi

nINSERTIOonCONTIG2=$(cat ${locTMP}insertion.mapped.paf | wc -l )
echo ${nLOG}:-:CONIG_number-insertions-afterReduction=$nINSERTIOonCONTIG2 >> ${locTMP}log.txt
nLOG=$(( nLOG + 1 ))

if [[ $nINSERTIOonCONTIG2 -eq 0 ]]; then
  echo 0:-:STATUS=InsertionNotInContig >> ${locTMP}log.txt
  exit
elif [[ $nINSERTIOonCONTIG2 -gt 1 ]]; then
  echo 0:-:STATUS=multipleInsertionsInContig >> ${locTMP}log.txt
  exit
fi

#determine fraction of sniffles detected insertion in contig
fractINSERTIONonCONTIG=$( awk '{printf "%3.0f\n", ($4-$3)*100/$2}' ${locTMP}insertion.mapped.paf)
echo ${nLOG}:-:CONTIG_fraction-insertion=$fractINSERTIONonCONTIG >> ${locTMP}log.txt
nLOG=$(( nLOG + 1 ))
if [[ $fractINSERTIONonCONTIG -lt 50 ]]; then
  echo 0:-:STATUS=InsertionInContigTooSmall >> ${locTMP}log.txt
  exit
fi

#create flank bed file
awk -v OFS="\t" -v TMP=$locTMP '{
  if($8<30000){ LEFT=$8;}else{LEFT=30000}
  if($7-$9<30000){ RIGHT=$7-$9;}else{RIGHT=30000}

  print $6,$8-LEFT,$8-100,"usFLANK",0,"+"
  print $6,$9+100,$9+RIGHT,"dsFLANK",0,"+"
  print $6,$8-100,$9+100,"insertion",0,"+" >TMP "insertion.bed"
}' ${locTMP}insertion.mapped.paf > ${locTMP}flanks.bed

#extract insertion sequence
bedtools getfasta  -fo ${locTMP}insertion.fa -fi ${locTMP}out-corr.fasta -bed ${locTMP}insertion.bed -name
INSERTION_sequence_ctg=$(cat ${locTMP}insertion.fa | seqkit fx2tab | cut -f 2)
echo ${nLOG}:-:INSERTION_sequence_ctg=$INSERTION_sequence_ctg >> ${locTMP}log.txt
nLOG=$(( nLOG + 1 ))

#extract flank sequence
bedtools getfasta  -fo ${locTMP}flanks.fa -fi ${locTMP}out-corr.fasta -bed ${locTMP}flanks.bed -name

#determine length of flanks and if they might be too short
flankTooShort=$(seqkit fx2tab --name --length ${locTMP}flanks.fa | 
  awk -v OFS="\t" '{
    if($NF<5000){
      if(X=="")X=$1"_"$NF; else X=X":"$1"_"$NF
    }
  }
  END{
    if(X==""){
      print "OK"
    }else{
      print "flankShort:"X
    }
  }'
  )

echo ${nLOG}:-:FLANK_lengthStatus=$flankTooShort >> ${locTMP}log.txt
nLOG=$(( nLOG + 1 ))

###################################################################################################
#determine flank locations in the genome 

#performed for each flank individually to make reporting easier
for FLANK in us ds; do
  echo $FLANK
  #extract current flank sequence and map it to the genome
  seqkit grep --line-width 0 -r -p $FLANK ${locTMP}flanks.fa | 
  minimap2 -x map-ont --secondary=no -t $THREADS ${assemblyFASTA}  - > ${locTMP}flanks.mapped.${FLANK}.paf
  sleep 10s

  #determine how often the flank maps in the genome
  nFLANKmappings=$(cat ${locTMP}flanks.mapped.${FLANK}.paf | wc -l)
  echo ${nLOG}:-:nFLANKmappings_${FLANK}=$nFLANKmappings >> ${locTMP}log.txt
  nLOG=$(( nLOG + 1 ))
  if [[ $nFLANKmappings -gt 1 ]]; then
    echo ${nLOG}:-:FLANK_n-genome-mapping_${FLANK}=${FLANK}FLANK_nMAPhigh >> ${locTMP}log.txt
    nLOG=$(( nLOG + 1 ))
  elif [[ $nFLANKmappings -lt 1 ]]; then
    echo ${nLOG}:-:FLANK_n-genome-mapping_${FLANK}=${FLANK}FLANK_unmapped >> ${locTMP}log.txt
    nLOG=$(( nLOG + 1 ))
  else
    echo ${nLOG}:-:FLANK_n-genome-mapping_${FLANK}=1 >> ${locTMP}log.txt
    nLOG=$(( nLOG + 1 ))
  fi


  FLANKendDIST=$( cat ${locTMP}flanks.mapped.${FLANK}.paf |
    awk -v FLANK=$FLANK -v TMPdir=$locTMP  -v OFS="\t" '{ 
      if(FLANK == "us"){ X=$2-$4}
      if(FLANK == "ds"){ X=$3}
      print X
      print X,$0 > TMPdir "multiple_flank_mappings."FLANK".txt"
    }' | awk '{if(NR==1) X=$1; else X=X"-"$1} END{print X}' )
  echo ${nLOG}:-:FLANK_dist-to-insertion-onGenome_${FLANK}=$FLANKendDIST >> ${locTMP}log.txt
  nLOG=$(( nLOG + 1 ))

  if [[ -s ${locTMP}multiple_flank_mappings.${FLANK}.txt  ]]; then
    mv ${locTMP}flanks.mapped.${FLANK}.paf ${locTMP}flanks.mapped.${FLANK}.multi.paf

    sort -k1,1n ${locTMP}multiple_flank_mappings.${FLANK}.txt | head -n 1 | 
    cut --complement -f 1 > ${locTMP}flanks.mapped.${FLANK}.paf

  fi

  FLANKendDIST2=$( cat ${locTMP}flanks.mapped.${FLANK}.paf |
    awk -v FLANK=$FLANK -v TMPdir=$locTMP  '{ 
      if(FLANK == "us"){ X=$2-$4}
      if(FLANK == "ds"){ X=$3}
      print X
    }' | awk '{if(NR==1) X=$1; else X=X"-"$1} END{print X}' )
  echo ${nLOG}:-:FLANK_dist-to-insertion-onGenome-afterReduction_${FLANK}=$FLANKendDIST2 >> ${locTMP}log.txt
  nLOG=$(( nLOG + 1 ))

  if [[ $FLANKendDIST2 -gt 200 || $FLANKendDIST2 -lt -200 || $FLANKendDIST2 == *"-"* ]]; then
    echo ${nLOG}:-:FLANK_dist-STATUS_${FLANK}=${FLANK}FLANK_tooDistant >> ${locTMP}log.txt
    nLOG=$(( nLOG + 1 ))
    SWITCH=Y
  else
    echo ${nLOG}:-:FLANK_dist-STATUS_${FLANK}=OK >> ${locTMP}log.txt
    nLOG=$(( nLOG + 1 ))
  fi

  FLANKstrand=$(cat ${locTMP}flanks.mapped.${FLANK}.paf |
    awk '{print $5}')
  echo ${nLOG}:-:FLANK_MapStrand_${FLANK}=$FLANKstrand >> ${locTMP}log.txt
  nLOG=$(( nLOG + 1 ))

done

if [[ -n ${SWITCH+x} ]]; then
  echo 0:-:STATUS=FLANKS_nOK >> ${locTMP}log.txt
  exit
fi

echo 0:-:STATUS=OK >> ${locTMP}log.txt


exit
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
