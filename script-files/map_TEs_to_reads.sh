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

#---------------------------------------------------------------------------------------------
#create minimap2 index
if [[ ! -f ${locTMP}reads.mmi ]]; then
  ${SINGULARITYdir}minimap2.simg minimap2 -x map-ont -t $CORES -d ${locTMP}reads.mmi $INFILE
  ${SINGULARITYdir}minimap2.simg minimap2 -x map-ont -t $CORES -d ${locTMP}TEs.mmi $TEconsensus
fi

#---------------------------------------------------------------------------------------------
#mapping of nanopore reads against the TE index

#@ ${SINGULARITYdir}minimap2.simg minimap2 -x map-ont -t $CORES ${locTMP}TEs.mmi $INFILE |
#@   sort -k1,1 -k3,3n >${locTMP}mapped-reads_to_TEs.paf

#@ #---------------------------------------------------------------------------------------------
#@ #generate bed-file for TEs including flanking regions in reads
#@ awk -v OFS="\t" -v TEgap=$TEgap -v blockSIZE=$blockSIZE '

#@ function classify_type(nTE, US, DS)
#@ {
#@   if(nTE == 1 ){
#@     if(US > 2000 && DS > 2000){
#@       return "single-distant"
#@     }else{
#@       return "single-close"
#@     }
#@   }else{
#@     if(US > 2000 && DS > 2000){
#@       return "multiple-distant"
#@     }else{
#@       return "multiple-close"
#@     }
#@   }
#@ }

#@ {
#@   if(NR==1){
#@     #read in all required features of the first read
#@     oldID=$1
#@     oldLENGTH=$2
#@     oldSTART=$3
#@     oldEND=$4
#@     usEND=0
#@     TEcontent=$6"-"$11
#@     BLOCKsize=$11
#@     TEcounter=1
#@   }else{
#@     if($1 == oldID){
#@       #code if still the same read
#@       if($3<oldEND+TEgap){
#@         #code if TE fragments are very close to each other
#@         oldEND=$4
#@         #add TE id to the TEcontent
#@         TEcontent=TEcontent":!:"$6"-"11
#@         #add gap and new alignment to blocksize
#@         BLOCKsize+=($3-oldEND)+$11
#@         TEcounter+=1
#@       }else{
#@         #print out old TE block and initiate a new block as too distant to previous
#@         if(length(TEcontent)>150){TEcontent=substr(TEcontent,1,150)}

#@         TYPE=classify_type(TEcounter, oldSTART-usEND, $3-oldEND)
#@         print oldID,oldSTART,oldEND,"TYPE="TYPE"::SIZE="BLOCKsize"::usDIST="oldSTART-usEND"::dsDIST="$3-oldEND"::TEs="TEcontent,0,"+"
#@         usEND=oldEND
#@         oldID=$1
#@         oldLENGTH=$2
#@         oldSTART=$3
#@         oldEND=$4
#@         TEcontent=$6"-"$11
#@         BLOCKsize=$11
#@         TEcounter=1
#@       }
#@     }else{
#@       #code if new read is reached
#@       if(length(TEcontent)>150){TEcontent=substr(TEcontent,1,150)}
#@       TYPE=classify_type(TEcounter, oldSTART-usEND, oldLENGTH-oldEND)
#@       print oldID,oldSTART,oldEND,"TYPE="TYPE"::BLOCKsize="BLOCKsize"::usDIST="oldSTART-usEND"::dsDIST="oldLENGTH-oldEND"::TEs="TEcontent,0,"+"
#@       usEND=0
#@       oldID=$1
#@       oldLENGTH=$2
#@       oldSTART=$3
#@       oldEND=$4
#@       TEcontent=$6"-"$11
#@       BLOCKsize=$11
#@       TEcounter=1
#@     }
#@   }
#@ }' ${locTMP}mapped-reads_to_TEs.paf >  ${locTMP}TEs_in_reads.bed

#@ #generate TEs with flanking regions to filter against the genome
#@ awk -v OFS="\t" '{
#@   n=split($4, splitNAME,/::|=/)
#@   if(NR==1){
#@     for(i=1; i<=n; i++){
#@       if(splitNAME[i] == "usDIST"){usCOL=i+1}  
#@       if(splitNAME[i] == "dsDIST"){dsCOL=i+1}
#@       if(splitNAME[i] == "BLOCKsize"){BLOCKsizeCOL=i+1}
#@     }
#@   }
#@   if(splitNAME[usCOL]>2000){US=$2-2000;}else US=$2-splitNAME[usCOL]
#@   if(splitNAME[dsCOL]>2000){DS=$3+2000;}else DS=$3+splitNAME[dsCOL]
#@   print $1,US,DS,$4,0,"+"
#@ }' ${locTMP}TEs_in_reads.bed >${locTMP}flanking-regions.bed

#@ #@ rm -rf ${locTMP}reads.fa.fa*
#@ #@ seqkit fq2fa --line-width 0 $INFILE  >${locTMP}reads.fa

#@ bedtools getfasta -s -name -fi ${locTMP}reads.fa -bed ${locTMP}flanking-regions.bed -fo ${locTMP}flanking-regions.fa

#@ #remove entries from hub
#@ while [[ -f ${ASSEMBLYhub}wait.txt ]]; do
#@   sleep 10s
#@ done
#@ #block hub for other processes
#@ touch ${ASSEMBLYhub}wait.txt
#@ awk -v FS="\n" -v RS="\n\n" -v OFS="\t" -v ORS="\n\n" '{
#@ if($1 !~ "track TE_with_flanking") print
#@ }' ${ASSEMBLYhub}${ASSEMBLYversion}/trackDb.txt >${ASSEMBLYhub}${ASSEMBLYversion}/trackDb.tmp
#@ mv ${ASSEMBLYhub}${ASSEMBLYversion}/trackDb.tmp ${ASSEMBLYhub}${ASSEMBLYversion}/trackDb.txt
#@ #unblock hub
#@ rm -rf ${ASSEMBLYhub}wait.txt

#@ #process flanking regions for all types
#@ for TYPE in single-distant single-close multi-distant multi-close; do
#@   echo $TYPE
#@   #filter reads, map with minimap and filter for primary and non chimeric mappings
#@   seqkit grep --use-regexp --line-width 0 --pattern $TYPE ${locTMP}flanking-regions.fa |
#@     minimap2 -ax map-ont -t $CORES ${TMPdir}ref.mmi - |
#@     samtools view -bS -F0x900- |
#@     samtools sort -o ${ASSEMBLYhub}${ASSEMBLYversion}/map-TEs/TE_with_flanking_${TYPE}.bam -@ $CORES

#@   samtools index ${ASSEMBLYhub}${ASSEMBLYversion}/map-TEs/TE_with_flanking_${TYPE}.bam

#@   #add track to hub
#@   touch ${ASSEMBLYhub}wait.txt
#@   printf "track TE_with_flanking_${TYPE}\ntype bam\nbamColorMode strand\nshowNames on\nmaxWindowToDraw 10000000\nvisibility squish\nbigDataUrl map-TEs/TE_with_flanking_${TYPE}.bam\nshortLabel TE+flanking-regions_${TYPE}\nlongLabel TE blocks with upstram and downstrem flanking regions of max 2 kb - TYPE = ${TYPE}\ngroup map-TEs\n\n" >>${ASSEMBLYhub}${ASSEMBLYversion}/trackDb.txt
#@   rm -rf ${ASSEMBLYhub}wait.txt
#@ done


#@ #---------------------------------------------------------------------------------------------
#@ #filter single-distant for only-genomic missing insertions
#@ seqkit grep --use-regexp --line-width 0 --pattern single-distant ${locTMP}flanking-regions.fa |
#@     minimap2 -x map-ont -t $CORES ${TMPdir}ref.mmi - |
#@     awk -v OFS="\t" '{
#@       if($11 > $2-500 ){
#@         print
#@       }
#@     }' > ${locTMP}genome_contained_TEs.paf

#@ #filter out genome contained reads
#@ seqkit grep --use-regexp --line-width 0 --pattern single-distant ${locTMP}flanking-regions.fa | 
#@ seqkit fx2tab | 
#@ awk -v OFS="\t" -v TEpresent=${locTMP}genome_contained_TEs.paf -v locTMP=$locTMP '
#@ BEGIN{
#@   while((getline LINE < TEpresent) > 0) {
#@     split(LINE, splitLINE,/\t| /)
#@     PRESENT[splitLINE[1]]=LINE
#@   }
#@ }
#@ {
#@   if($1 in PRESENT){
#@     print ">"$1"\n"$NF > locTMP "flanking-regions.TEpresent.fa"
#@   }else{
#@     SEQus=substr($NF,1,2000)
#@     SEQds=substr($NF,length($NF)-2000,2000)
#@     SEQ=SEQus SEQds
#@     print ">"$1"\n"SEQ > locTMP "flanking-regions.TEabsent.fa"
#@   }
#@ }'

#@ minimap2 -x map-ont -t $CORES ${TMPdir}ref.mmi ${locTMP}flanking-regions.TEabsent.fa | 
#@   awk -v OFS="\t" -v locTMP=$locTMP '{
#@     X[$1]["LINE"][$6"_"$8]=$0
#@     X[$1]["COUNT"]+=1
#@   }
#@   END{
#@     for(READ in X){
#@       if(X[READ]["COUNT"]<=1){
#@         for(POS in X[READ]["LINE"]){
#@           print X[READ]["LINE"][POS] > locTMP "flanking-regions.TEabsent.uniqMapping.paf"
#@         }
#@       }else{
#@         for(POS in X[READ]["LINE"]){
#@           print X[READ]["LINE"][POS] > locTMP "flanking-regions.TEabsent.multiMapping.paf"
#@         }
#@       }
#@     }
#@   }' 

#@ #create bed-tracks from the TEabsent unique mappings
#@ awk -v OFS="\t" '{
#@   print $6,$8,$9,$1,0,"+"
#@ }' ${locTMP}flanking-regions.TEabsent.uniqMapping.paf |
#@ LC_COLLATE=C sort -k1,1 -k2,2n > ${locTMP}flanking-regions.TEabsent.uniqMapping.bed

#@ bedToBigBed ${locTMP}flanking-regions.TEabsent.uniqMapping.bed ${TMPdir}chrom.size ${ASSEMBLYhub}${ASSEMBLYversion}/map-TEs/flanking-regions.TEabsent.uniqMapping.bb

#@ #block hub for other processes
#@ touch ${ASSEMBLYhub}wait.txt

#@ awk -v FS="\n" -v RS="\n\n" -v OFS="\t" -v ORS="\n\n" '{
#@ if($1 !~ "track TEabsent_flanking-regions") print
#@ }' ${ASSEMBLYhub}${ASSEMBLYversion}/trackDb.txt >${ASSEMBLYhub}${ASSEMBLYversion}/trackDb.tmp
#@ mv ${ASSEMBLYhub}${ASSEMBLYversion}/trackDb.tmp ${ASSEMBLYhub}${ASSEMBLYversion}/trackDb.txt

#@ printf "track TEabsent_flanking-regions\ntype bigBed\nshowNames on\nmaxWindowToDraw 10000000\nvisibility squish\nbigDataUrl map-TEs/flanking-regions.TEabsent.uniqMapping.bb\nshortLabel TEabsent_uniq\nlongLabel  upstream and downstream 2kb of TE insertions not contained in the genome\ngroup map-TEs\n\n" >>${ASSEMBLYhub}${ASSEMBLYversion}/trackDb.txt
#@ rm -rf ${ASSEMBLYhub}wait.txt

#@ #collapse mappings to a single central region
#@ bedtools genomecov -bga -i ${locTMP}flanking-regions.TEabsent.uniqMapping.bed -g ${TMPdir}chrom.size | 
#@ awk -v OFS="\t" '{
#@   if(NR==1){
#@     oldVALUE=$4
#@   }else{
#@     if($4 != 0 ){
#@       if($4>oldVALUE){
#@         oldVALUE=$4
#@         oldLINE=$0
#@       }
#@     }else{
#@       split(oldLINE,splitLINE,/ |\t/)
#@       MID=(splitLINE[2]+splitLINE[3])/2
#@       printf "%-10s %.0f %.0f %.0f\n", splitLINE[1], MID-50, MID+50, splitLINE[4]
#@       oldVALUE=0
#@     }
#@   }
#@ }' |awk -v OFS="\t" '{print $1,$2,$3}' > ${locTMP}replace.bed

#@ bedtools maskfasta -fi $assemblyFASTA -bed ${locTMP}replace.bed -fo ${locTMP}masked.fa.tmp
#@ seqkit seq --line-width 0 ${locTMP}masked.fa.tmp |
#@ sed 's/NNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNN/NNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNN/g' > ${locTMP}masked.fa

#@ rm -rf ${OPENdir}TGS-output/
#@ mkdir -p ${OPENdir}TGS-output/
#@ echo ${OPENdir}TGS-output/
#@ TGS-GapCloser --scaff ${locTMP}masked.fa --reads $INFILE --output ${OPENdir}TGS-output/single-distant --ne >${OPENdir}TGS-output/pipe.log 2>${OPENdir}TGS-output/pipe.err


awk -v OFS="\t" '{
    print $1,$2-2000,$2,"US_"$1"_"$2"-"$3
    print $1,$3,$3+2000,"DS_"$1"_"$2"-"$3
}'  ${locTMP}replace.bed > ${locTMP}flanking-region.bed

bedtools getfasta -name -fi $assemblyFASTA -bed ${locTMP}flanking-region.bed -fo ${locTMP}flanking-regions.fa

minimap2 -x map-ont -t $CORES ${locTMP}reads.mmi ${locTMP}flanking-regions.fa > ${locTMP}test.paf

awk -v OFS="\t" '{
  ID=$1
  sub("US_","",ID)
  sub("DS_","",ID)
  X[ID][$6]["COUNT"]+=1
  X[ID][$6]["LINE"]=$0
}
END{
  for(REG in X){
    for(READ in X[REG]){
      print REG,READ,X[REG][READ]["COUNT"]
    }
  }
}' ${locTMP}test.paf | head -n 20
exit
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
 }' ${TMPdir}map_reads/coverage-fraction.bg >${locTMP}coverage-fraction.filtered.bg

bedtools bamtobed -i ${ASSEMBLYhub}${ASSEMBLYversion}/map-TEs/mapped_noTEpresent.filtered.bam | head

exit
###################################################################################################
PROCESSED_TIME=$(echo -e $(date "+%s") "$TIME" | mawk '{ print ($1-$2)/60 }')
echo "mapping TEs to the raw-reads - processing_time=" "${PROCESSED_TIME}" >>"${OPENdir}time-log.txt"

exit
