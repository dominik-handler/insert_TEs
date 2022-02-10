###############################################################################################
set -u

# Argument = -i input -c chunksize -D blast-database -v
usage() {
  cat <<EOF
  usage: $0 options
  
  ###############################################################################
  This tool calculates read counts on a template of choice. It reportes the 
  counts for both, the sense and the antisense strand.
  
  usage: [PATH]/selectUTRs [options] -F 
  
  OPTIONS:
      -h  Show this message
      -G  Genotype
            needs to be the same as for the nanopore reads
      -m  minimum detected TE fragment size [ default=500 ]
      -g  maximum gap between TE mappings for merging them [ default=100 ]
      -b  size of flanking regions to be mapped [ default=1000 ]
      -T  location of the TE consensus file
            [default="/groups/brennecke/pipelines/utilities/AnnotationPipeline/dmel/dm6/TE_annot_new_WO_DUST.fa"]
      -O  supply output folder
            [default="/appdata/vbc-static-extern/brennecke/tmp/dominik_XA12B/nanopore/TE_insertion_mapping/"]
      -t  supply path for base-temporary directory for non-permanent storage
            [default="/scratch/brennecke/handler/nanopore/map-TEs/"]
      -x  compute all steps in local mode - if not set some steps will be submitted to the cluster for faster debug-runs
      -M  set flag for local processing of the first 20 insertions (use only if multiple cores available)
      -R  set flag for cluster processing of insertions even if main run local (use only if multiple cores available)
      -C  set flag for local processing (use only if multiple cores available)
      -D  sed debug mode - does not trigger git commit
      -F  force delete everything before restarting the script
EOF
}

GENOTYPE=
minTE=500
TEgap=500
blockSIZE=1000
TEconsensus="/groups/brennecke/pipelines/utilities/AnnotationPipeline/dmel/dm6/TE_annot_new_WO_DUST.fa"
OPENdir="/appdata/vbc-static-extern/brennecke/tmp/dominik_XA12B/nanopore/TE_insertion_mapping/"
TMPdir="/scratch/brennecke/handler/nanopore/map-TEs/"
multiLOCAL=N
multiCLUSTER=N
COMPUTING=C
DEBUG=N
ALL=N
FORCE=

while getopts ÒhG:m:g:b:T:O:t:xMRCDF,Ó OPTION; do
  case $OPTION in
  h)
    usage
    exit 1
    ;;
  G)
    GENOTYPE=$OPTARG
    ;;
  m)
    minTE=$OPTARG
    ;;
  g)
    TEgap=$OPTARG
    ;;
  b)
    blockSIZE=$OPTARG
    ;;
  T)
    TEconsensus=$OPTARG
    ;;
  O)
    OPENdir=$OPTARG
    ;;
  t)
    TMPdir=$OPTARG
    ;;
  x)
    ALL=Y
    ;;
  M)
    multiLOCAL=Y
    ;;
  R)
    multiCLUSTER=Y
    ;;
  C)
    COMPUTING=L
    ;;
  D)
    DEBUG=Y
    ;;
  F)
    FORCE=Y
    ;;
  ?)
    usage
    exit
    ;;
  esac
done

###################################################################################################
#test supplied variables or set default values
NANOpath=/groups/brennecke/handler/nanopore/

#determine assemblyNAME from assemblyFASTA if no value supplied
if [[ -z $GENOTYPE ]]; then
  #usage
  printf "!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!\n"
  printf "       Please provide the genotype to analyze \n"
  printf "!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!\n\n"
  exit
fi

#test TE consensus file
if [[ ! -f $TEconsensus ]]; then
  printf "
  please supply valid path to TE consensus fasta file
  the supplied file $TEconsensus does not exist
  \n"
  exit
fi

###################################################################################################
#determine nanopore runs to use for assembly

#determine available RUNs for current genotype and molecule type
ls -l ${NANOpath} | grep ${GENOTYPE} | grep DNA | awk -v OFS="\t" '{print NR, $NF}' >${TMPdir}available_runs.txt
nRUNs=$(cat ${TMPdir}available_runs.txt | wc -l)

if [[ $nRUNs -eq 0 ]]; then
  printf "\n!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!\n"
  printf "       Genotype wrong - no Nanopore runs available \n"
  printf "!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!\n\n"
  exit
fi

cat ${TMPdir}available_runs.txt

#ask user for input
rm -rf ${TMPdir}selected-runs.txt
while true; do
    read -p "Which Nanopore Run's to analyze? [# in list above or comma separate list or A for all]" NR
  case $NR in
  [1-9] | [1-9][0-9])
    cat ${TMPdir}available_runs.txt | awk -v locTMP=${TMPdir} -v xNR=$NR ' BEGIN {xswitch=0}; 
            { if($1==xNR) { xswitch=1; print "RUN \""$0"\" selected"; print $NF > locTMP "selected-run.txt" } }
                END { print xswitch > locTMP"switch.txt"}' | tr '\t' ' '
    switch=$(cat ${TMPdir}switch.txt)
    if [[ $switch == 1 ]]; then
      RUNs=$(cat ${TMPdir}selected-run.txt)
      break
    else
      cat ${TMPdir}available_runs.txt
      printf "\nplease select existing run \n\n"
    fi
    ;;
  [Aa])
    RUNs=$(cat ${TMPdir}available_runs.txt | cut -f 2 | tr '\n' '\t')
    break
    ;;
  *)
    echo $NR | awk -v INFILE=${TMPdir}available_runs.txt -v OUTFILE=${TMPdir}selected-runs.txt '
                    BEGIN{
                      while((getline RAW_LINES < INFILE) > 0) {split(RAW_LINES,splitLINES,/\t| /); availSELECTION[splitLINES[1]]=splitLINES[2] }
                      EXIT="Y"
                    } 
                    { 
                      N=split($1, X, /,/)
                      if( N==1) {
                        print  "\n\n\nplease supply runs in a valid comma separated format"
                      }else{
                        for( i in X){
                          if( X[i] in availSELECTION ) {
                            if(OUTSTRING==""){
                              OUTSTRING=availSELECTION[X[i]]
                            }else{
                              OUTSTRING=OUTSTRING" "availSELECTION[X[i]]
                            }
                          }else{
                            print "selected run #"X[i]" not available for selection" 
                            EXIT=N
                          }
                        }
                        if(EXIT == "Y" ){
                          print OUTSTRING > OUTFILE 
                        }
                      }
                    }'
    if [[ -f ${TMPdir}selected-runs.txt ]]; then
      RUNs=$(cat ${TMPdir}selected-runs.txt)
      break
    fi
    ;;

  esac

done
subRUNs=$(echo $RUNs | tr ' ' '\t' | tr '\t' '~')  


#@!@#
#separator for printing of settings to log
###################################################################################################
#variable-setup

OPENdir=${OPENdir}TEintegration/${GENOTYPE}
SINGULARITYdir=${TMPdir}singu/
TMPdir=${TMPdir}TEintegration/$GENOTYPE

#wipe directories completely if clean restart requested
if [[ $FORCE == Y ]]; then
  rm -rf $OPENdir
  rm -rf $TMPdir
fi

#create required directories
mkdir -p $OPENdir
mkdir -p $TMPdir
mkdir -p $SINGULARITYdir

###################################################################################################
#preset scripts

#determine script-location$
SOURCE="${BASH_SOURCE[0]}"
while [ -h "$SOURCE" ]; do # resolve $SOURCE until the file is no longer a symlink
  DIR="$(cd -P "$(dirname "$SOURCE")" && pwd)"
  SOURCE="$(readlink "$SOURCE")"
  [[ $SOURCE != /* ]] && SOURCE="$DIR/$SOURCE" # if $SOURCE was a relative symlink, we need to resolve it relative to the path where the symlink file was located
done

SCRIPTdirRAW="$(cd -P "$(dirname "$SOURCE")" && pwd)"
SCRIPTdirRAW="${SCRIPTdirRAW}/"
SCRIPTdir="${SCRIPTdirRAW}script-files/"
UTILITYdir="${SCRIPTdirRAW}utility-files/"

#move scripts to TMP-directory
rm -rf ${TMPdir}script-files
cp -r ${SCRIPTdir} ${TMPdir}script-files
SCRIPTdir=${TMPdir}script-files/

mv ${TMPdir}script-files/main.sh ${TMPdir}script-files/mTE_${assemblyNAME}_${minTE}

###############################################################################################
#download all singularity images required

cd ${SINGULARITYdir}
singularity pull --disable-cache --name minimap2.simg shub://singularity.vbc.ac.at/brenneckelab/minimap2:master
#singularity pull --disable-cache --name flye.simg shub://singularity.vbc.ac.at/brenneckelab/flye:master
singularity pull --disable-cache --name sniffles.simg shub://singularity.vbc.ac.at/brenneckelab/sniffles:master
singularity pull --disable-cache --name basicTools.simg shub://singularity.vbc.ac.at/brenneckelab/basictools:master
singularity pull --disable-cache --name repeatmasker.simg shub://singularity.vbc.ac.at/brenneckelab/repeatmasker:master
singularity pull --disable-cache --name whatshap.simg shub://singularity.vbc.ac.at/brenneckelab/whatshap:master

###################################################################################################
#report settings and initiate log-files

cd ${SCRIPTdirRAW}

if [[ $DEBUG != Y ]]; then

  #ask for commit-message
  while true; do
    read -r -p "Plese specify a commit-message: " msg
    case $msg in
    [Nn]) break ;;
    *)
      commitMESSAGE=$msg
      break
      ;;
    esac
  done

  #commit all changes
  git add .
  if [[ -z $commitMESSAGE ]]; then
    git commit -m "automatic commit on submission"
  else
    git commit -m "$commitMESSAGE"
  fi
  #git push --all
fi
commitID=$(git log -1 --pretty=format:"%h")

printf "\n\n############################################################################\n\n" >>"${OPENdir}log.txt"
printf "CommitID= ${commitID}\n\n" >>"${OPENdir}log.txt"
echo ${OPENdir}

###################################################################################################
mkdir -p ${OPENdir}settings/
cat ${SCRIPTdirRAW}*.sh |
  awk -v RS="#@!@#" '{if (NR==1) print }' >${OPENdir}settings/SETTINGS_${commitID}.log

TIME="$(date "+%s")"

#report settings to log
printf "
assemblyFASTA=$assemblyFASTA
assemblyVERSION=${assemblyVERSION}
assemblyNAME=$assemblyNAME
nanoporeFASTQ=$nanoporeFASTQ
TEconsensus=$TEconsensus
minTE=$minTE
OPENdir=$OPENdir
TMPdir=$TMPdir
">>${OPENdir}log.txt

###################################################################################################
#submit main-run script
LOG=${OPENdir}/LOGs/
if [[ $COMPUTING == C ]]; then
  rm -rf ${LOG}/*
fi
mkdir -p ${LOG}
cd $LOG

COMMAND="${SCRIPTdir}/mTE_${assemblyNAME}_${minTE}"
VARI="OPENdir=${OPENdir},assemblyVERSION=${assemblyVERSION},TMPdir=${TMPdir},SINGULARITYdir=${SINGULARITYdir},COMPUTING=${COMPUTING},SCRIPTdir=${SCRIPTdir},UTILITYdir=${UTILITYdir},LOG=${LOG},FORCEhub=${FORCEhub},FORCE=${FORCE},assemblyFASTA=${assemblyFASTA},assemblyNAME=${assemblyNAME},nanoporeFASTQ=${nanoporeFASTQ},ASSEMBLYhub=${ASSEMBLYhub},TEconsensus=${TEconsensus},minTE=${minTE},TEgap=${TEgap},blockSIZE=${blockSIZE},multiLOCAL=${multiLOCAL},multiCLUSTER=${multiCLUSTER},ALL=${ALL}"

if [[ $COMPUTING == C ]]; then
  sbatch "$COMMAND" $VARI
else
  if [[ -z ${SLURM_JOB_ID+x} ]]; then
    srun --cpus-per-task=10 --mem-per-cpu=5g --qos=short $COMMAND ${VARI}
  else
    $COMMAND ${VARI}
  fi
fi

