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
      -C  set flag for local processing (use only if multiple cores available)
      -D  sed debug mode - does not trigger git commit
      -A  analyze all libraries for genotype
      -F  force delete everything before restarting the script
      -H  force re-generation of the hub
EOF
}

COMPUTING=C
DEBUG=N
ALL=
FORCE=
FORCEhub=

while getopts ÒhCDAFH,Ó OPTION; do
	case $OPTION in
	h)
		usage
		exit 1
		;;
	C)
		COMPUTING=L
		;;
	D)
		DEBUG=Y
		;;
	A)
		ALL=A
		;;
	F)
		FORCE=Y
		;;
	H)
		FORCEhub=Y
		;;
	?)
		usage
		exit
		;;
	esac
done

###################################################################################################
#supply genotype
GENO="flyGSC"

#Name of genome to assembly run (as determined in the assembly pipeline)
minTEsize=500

#NAME addition
NAMEaddition="ngmlr"

#location of TE consensus file
TEconsensus="/groups/brennecke/pipelines/utilities/AnnotationPipeline/dm6/TE_annot_new_WO_DUST.fa"

#location of the reference fasta file
refFASTA="/groups/brennecke/pipelines/utilities/AnnotationPipeline/dm6/genome_no-Mito_excl-Y.fa"
chromLENGTH="/groups/brennecke/pipelines/utilities/AnnotationPipeline/dm6/chrom.sizes"

#location of the raw-data (top folder containing all runs)
RAW="/groups/brennecke/handler/nanopore/"

#supply basecall version of data for polishing
BCversion="ALBACORE_2.3.3"

#path to open-directory
OPEN="/groups/brennecke/www/tmp/dominik_XA12B/nanopore/TE_insertion_mapping/"

#web address of open-directory
HTTP="http://brenneckelab.imba.oeaw.ac.at/tmp/dominik_XA12B/nanopore/TE_insertion_mapping/"


#path to tmp-storage
TMP="${SCRATCHDIR}/nanopore/polished-assembly/"

#@!@#
#separator for printing of settings to log
###################################################################################################
#variable-setup
DATE_OF_DAY=$(date +%F)
FULL_DATE=$(date)
#DATE_OF_DAY=2017-02-14

if [[ -z $NAMEaddition ]]; then
  NAME=minTE_${minTEsize}
else
  NAME=minTE_${minTEsize}_$NAMEaddition
fi

OPENdir="${OPEN}${GENO}/${NAME}/"
TMPdir="${TMP}${GENO}/${NAME}/"
SINGULARITYdir=${TMPdir}singu/

if [[ $FORCE == Y ]]; then
  rm -rf $OPENdir
  rm -rf $TMPdir
fi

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

mv ${TMPdir}script-files/main.sh ${TMPdir}script-files/mTE_${minTEsize}

###############################################################################################
#download all singularity images required

ml singularity/2.5.2

cd ${SINGULARITYdir}
singularity pull --name NanoPlot.img shub://dominik-handler/AP_singu:nanoplot
singularity pull --name filtlong.img shub://dominik-handler/AP_singu:filtlong
singularity pull --name minimap2.img shub://dominik-handler/AP_singu:minimap2
singularity pull --name samtools.img shub://dominik-handler/AP_singu:samtools
singularity pull --name ngmlr.img shub://dominik-handler/AP_singu:ngmlr
singularity pull --name kentutils.img shub://dominik-handler/AP_singu:kentutils

###################################################################################################
#report settings and initiate log-files

printf "Analysis start DATE+TIME = ${FULL_DATE}\n" >>"${OPENdir}log.txt"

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

###################################################################################################
mkdir -p ${OPENdir}settings/
cat ${SCRIPTdirRAW}*.sh |
	awk -v RS="#@!@#" '{if (NR==1) print }' >${OPENdir}settings/SETTINGS_${commitID}.log

TIME="$(date "+%s")"

###################################################################################################

#determine available RUNs for current genotype and molecule type
ls -l ${RAW} | grep ${GENO} | grep DNA | awk -v OFS="\t" '{print NR, $NF}' >${TMPdir}available_runs.txt
cat ${TMPdir}available_runs.txt

#ask user for input
rm -rf ${TMPdir}selected-runs.txt
while true; do
	if [[ -z $ALL ]]; then
		read -p "Which Nanopore Run's to analyze? [# in list above or comma separate list or A for all]" NR
	else
		NR=$ALL
	fi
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


###################################################################################################
#submit main-run script
LOG=${OPENdir}/LOGs/
rm -rf ${LOG}
mkdir -p ${LOG}
cd $LOG

subRUNs=$(echo $RUNs | tr ' ' '\t' | tr '\t' '~')

COMMAND="${SCRIPTdir}/mTE_${minTEsize}"
VARI="OPENdir=${OPENdir},TMPdir=${TMPdir},SINGULARITYdir=${SINGULARITYdir},COMPUTING=${COMPUTING},SCRIPTdir=${SCRIPTdir},UTILITYdir=${UTILITYdir},RAW=${RAW},LOG=${LOG},BCversion=${BCversion},subRUNs=${subRUNs},minTEsize=${minTEsize},refFASTA=${refFASTA},GENO=${GENO},HTTP=${HTTP},chromLENGTH=${chromLENGTH},TEconsensus=${TEconsensus},FORCEhub=${FORCEhub}"

module load slurm/17.02.7
echo computing $COMPUTING
if [[ $COMPUTING == C ]]; then
	sbatch "$COMMAND" $VARI
else
	if [[ -z ${SLURM_JOB_ID+x} ]]; then
		srun --cpus-per-task=10 --mem-per-cpu=5g --qos=short $COMMAND ${VARI}
	else
		$COMMAND ${VARI}
	fi
fi

exit
