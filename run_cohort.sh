#!/bin/bash

#############################################################
# Generates jobs for GLNexus_cohort pipeline                #
#############################################################
if [ -z ${1} ]; then 
    echo "ERROR: Input variable 'set' is unset. Please provide the name of the configuration set as the first argument."
    exit 1
else 
    export set=$1
fi
script_path=$(realpath "$0")
export script_dir=$(dirname "${script_path}")
conf_file="${script_dir}/configs/${set}.conf"
if [ ! -f "$conf_file" ]
then
    echo "ERROR: Configuration file not found: ${conf_file}"
    exit 1
else
	# Source the configuration file
	source "${conf_file}"
fi
### Required Variables Check ###
required_vars=("WORK_PATH" "ALIGN_DIR" "REFA" "BEDFILE" "MINDP" "MINGQ" "FIXOPTIONS" "ASSEMBLY" "COHORT_DIR" "NAME")

for var in "${required_vars[@]}"
do
    if [ -z "${!var:-}" ]
then
        echo "ERROR: Required variable '$var' is not set in the configuration file."
        exit 1
    fi
done

SLURM_ARGS="--exclude aoraki06"
export SLSBIN=${script_dir}/slurm_scripts
# get the module names and versions from a module_specifications file
# if in same directory as the pipeline script then look for that first, otherwise can export from the pipeline script (that probably sources a config file)
if [ -f ${script_dir}/module_specifications.sh ]; then
	source ${script_dir}/module_specifications.sh
else
	echo -e "Could not find file ${script_dir}/module_specifications.sh. Quitting.... "
	exit 1
fi
if [ -z ${NO_FIX_PLOIDY} ]; then
	if [ ! -z ${SAMPLE_FILE} ]; then
		if [ ! -f ${SAMPLE_FILE} ]; then
			echo -e "Can't find ${SAMPLE_FILE}. Quitting....."
			exit 1
		fi
	fi
fi

#Generate a date defined name 
if [ ! -z ${EXISTING_RUN} ]; then 
	DATED_NAME=${EXISTING_RUN}
else 
	DATED_NAME=$(date +%4Y%m%d)${NAME}
fi
# check squeue to see if any jobs running for this DATED_NAME
runtest="$(squeue -u $USER -o "%u %j %T" | awk -v run=${DATED_NAME} '$2 ~ run && ( $3 ~ /^RUNNING$/ || $3 ~ /^PENDING$/ ) { print $2 }' | wc -w)" 
if [ ${runtest} -gt 0 ]; then
    echo -e "\n${DATED_NAME} cohort has ${runtest} jobs currently running and or pending. Quitting...."
    exit 1
fi
export PROJECT_DIR=${WORK_PATH}/${set}/${DATED_NAME}
mkdir -p ${PROJECT_DIR}/slurm
if [ ! -f ${PROJECT_DIR}/vcf_list.txt ]; then
	# make the file of g.vcfs to use
	ls -d ${ALIGN_DIR}/*/*_DV.g.vcf.gz > ${PROJECT_DIR}/vcf_list.txt
	for i in $(cat ${PROJECT_DIR}/vcf_list.txt); do
		if [ ! -f $i ]; then
			failgvcfarray=(${failgvcfarray[@]} $i)
		fi
	done
	if (( ${#failgvcftarray[@]} != 0 )); then
		echo -e "The following alignment files could not be found:\n$(echo ${failgvcfarray[@]} | tr ' ' '\n')\nQuitting...."
		exit 1
	fi
fi
cd ${PROJECT_DIR}
# set up restart script
if [ ! -f ${PROJECT_DIR}/jobReSubmit.sh ]; then
	echo -e "#!/bin/bash\nexport EXISTING_RUN=\$(basename \$(dirname \$0))\n$0 ${@}" > ${PROJECT_DIR}/jobReSubmit.sh
	chmod +x ${PROJECT_DIR}/jobReSubmit.sh
fi
# make sure we have local copies of all the input files we need
if [ ! -z ${PED} ] && [ ! -f ${PROJECT_DIR}/pedfile.txt ]; then
	cp ${PED} ${PROJECT_DIR}/pedfile.txt
fi
if [ -z ${NO_FIX_PLOIDY} ]; then
	if [ ! -z ${PLOIDY_FILE} ]; then
		if [ ! -f ${PROJECT_DIR}/ploidy_file.txt ]; then
			cp ${PLOIDY_FILE} ${PROJECT_DIR}/ploidy_file.txt
		fi
	fi
	if [ -z ${SAMPLE_FILE} ]; then
		# only make this file if a sample file is not specified, but remake it it if this is a restart and database has not completed (allows fixes to be made for restart)
		if [ -f ${PROJECT_DIR}/sample_file.txt ]; then
			rm ${PROJECT_DIR}/sample_file.txt
		fi
		while read -r line; do
			ID=$(echo "$(basename ${line})" | awk -F"_" '{ print $1 }')
  			CHROMSEX_FILE=$(dirname ${line})/ChromosomalSex.sh
  			if [ -f ${CHROMSEX_FILE} ]; then
  				if grep "X_CHROMOSOMES=1" ${CHROMSEX_FILE} > /dev/null; then 
  					SC=X
  				elif grep "X_CHROMOSOMES=2" ${CHROMSEX_FILE} > /dev/null; then 
  					SC=XX
  				elif grep "X_CHROMOSOMES=3" ${CHROMSEX_FILE} > /dev/null; then 
  					SC=XXX
  				fi
  				if grep "Y_CHROMOSOMES=1" ${CHROMSEX_FILE} > /dev/null; then 
  					SC=${SC}Y
  				elif grep "Y_CHROMOSOMES=2" ${CHROMSEX_FILE} > /dev/null; then 
  					SC=${SC}YY
  				fi
  				if grep "X_CHROMOSOMES=1" ${CHROMSEX_FILE} > /dev/null; then 
  					if grep "Y_CHROMOSOMES=0" ${CHROMSEX_FILE} > /dev/null;then 
  						SC=X0
  					fi
  				fi
  				echo "${ID} ${SC}" >> ${PROJECT_DIR}/sample_file.txt
  			else 
  				echo -e "The file ${CHROMSEX_FILE} required to obtain the sex chromosome status for sample ${ID} can not be found. Quitting...."
  				exit 1
  			fi
		done < "${PROJECT_DIR}/vcf_list.txt"
	else
		cp ${SAMPLE_FILE} ${PROJECT_DIR}/sample_file.txt
	fi
fi
if [ ! -f ${BEDFILE} ]; then
	echo -e "Can't find ${BEDFILE}. Quitting....."
	exit 1
fi
NUMBER=$(cat ${PROJECT_DIR}/vcf_list.txt | wc -l)
if [ ${NUMBER} -gt 1200 ]; then 
	RESOURCES="--time=4-00:00:00 --mem=600G --cpus-per-task=48"
elif [ ${NUMBER} -gt 800 ]; then 
	RESOURCES="--time=4-00:00:00 --mem=400G --cpus-per-task=48"
elif [ ${NUMBER} -gt 400 ]; then 
	RESOURCES="--time=3-00:00:00 --mem=300G --cpus-per-task=36"
elif [ ${NUMBER} -gt 200 ]; then 
	RESOURCES="--time=2-00:00:00 --mem=200G --cpus-per-task=24"
elif [ ${NUMBER} -gt 100 ]; then 
	RESOURCES="--time=1-00:00:00 --mem=100G --cpus-per-task=18"
elif [ ${NUMBER} -gt 50 ]; then 
	RESOURCES="--time=1-00:00:00 --mem=100G --cpus-per-task=18"
else
	RESOURCES="--time=1-00:00:00 --mem=100G --cpus-per-task=18"
fi
(printf "%-22s" "GLNexus" 1>&2)
if [ ! -f ${PROJECT_DIR}/${DATED_NAME}_ID.list.done ]; then
	JOB_GLN=$(sbatch ${SLURM_ARGS} -J GLNexus_${set}_${DATED_NAME} ${RESOURCES} --parsable $SLSBIN/GLNexus.sl -o ${PROJECT_DIR}/${DATED_NAME}.bcf -i ${PROJECT_DIR}/vcf_list.txt -b ${BEDFILE} -r ${REFA})
	if [ $? -ne 0 ] || [ "$JOB_GLN" == "" ]; then
		(printf "FAILED!\n" 1>&2)
		exit 1
	else
		(printf "%s Log @ %s\n" "${JOB_GLN}" "${PROJECT_DIR}/slurm/Jointcall-${JOB_GLN}.out" 1>&2)
	fi
	depend="--dependency=afterok:${JOB_GLN}"
else
	(printf "done\n" 1>&2)
fi

(printf "%-22s" "FixVariants" 1>&2)
#if MINGQ or MINDP have not been set, set them to 0
if [ -z $MINGQ ]; then
	MINGQ=0
fi
if [ -z $MINDP ]; then
	MINDP=0
fi
if [ ! -f ${PROJECT_DIR}/${DATED_NAME}_FixVariants_GQ${MINGQ}_DP${MINDP}.vcf.gz.done ]; then
	if [ -z ${NO_FIX_PLOIDY} ]; then
		FIX_PLOIDY="-p ${PROJECT_DIR}/ploidy_file.txt -s ${PROJECT_DIR}/sample_file.txt"
	fi
	JOB_FIX=$(sbatch ${SLURM_ARGS} -J FixVariants_${set}_${DATED_NAME} ${depend} --parsable $SLSBIN/FixVariants_GLNexus.sl -i ${PROJECT_DIR}/${DATED_NAME}.bcf -o ${PROJECT_DIR}/${DATED_NAME}_FixVariants_GQ${MINGQ}_DP${MINDP}.vcf.gz -r ${REFA} ${FIX_PLOIDY} -d ${MINDP} -g ${MINGQ} ${FIXOPTIONS})
	if [ $? -ne 0 ] || [ "$JOB_FIX" == "" ]; then
		(printf "FAILED!\n" 1>&2)
		exit 1
	else
		(printf "%s Log @ %s\n" "${JOB_FIX}" "${PROJECT_DIR}/slurm/FixVariants_${JOB_FIX}.out" 1>&2)
	fi
	depend="--dependency=afterok:${JOB_FIX}"
else
	(printf "done\n" 1>&2)
fi
if [ ! -z ${PED} ]; then
	(printf "%-22s" "MendelViol" 1>&2)
	if [ ! -f ${PROJECT_DIR}/MendelianViolations/*_MendelianViolations*.tsv.done ]; then 
		MV_INPUT=${PROJECT_DIR}/${DATED_NAME}_FixVariants_GQ${MINGQ}_DP${MINDP}.vcf.gz
		JOB_MV=$(sbatch ${SLURM_ARGS} -J MendelViol_${set}_${DATED_NAME} ${depend} --parsable $SLSBIN/mendelviol.sl -i ${MV_INPUT} -p ${PROJECT_DIR}/pedfile.txt -o ${PROJECT_DIR} -m ${script_dir}/module_specifications.sh -a ${ASSEMBLY})
		if [ $? -ne 0 ] || [ "$JOB_MV" == "" ]; then
			(printf "FAILED!\n" 1>&2)
			exit 1
		else
			(printf "%s Log @ %s\n" "${JOB_MV}" "${PROJECT_DIR}/slurm/mendelviol-${JOB_MV}.out" 1>&2)
		fi
		depend="--dependency=afterok:${JOB_MV}"
	else
		(printf "done\n" 1>&2)
	fi
fi
if [ ! -f ${PROJECT_DIR}/move.done ]; then
	(printf "%-22s" "Move" 1>&2)
	JOB_MOVE=$(sbatch ${SLURM_ARGS} -J Move_${set}_${DATED_NAME} ${depend} --parsable $SLSBIN/Move.sl -p ${PROJECT_DIR} -d ${COHORT_DIR})
	if [ $? -ne 0 ] || [ "$JOB_MOVE" == "" ]; then
		(printf "FAILED!\n" 1>&2)
		exit 1
	else
		(printf "%s Log @ %s\n" "${JOB_MOVE}" "${PROJECT_DIR}/slurm/Move_GLNexus_${JOB_MOVE}.out" 1>&2)
	fi
	depend="--dependency=afterok:${JOB_MOVE}"
else
	(printf "done\n" 1>&2)
fi
(printf "%-22s" "Delete" 1>&2)
cd ~
JOB_DELETE=$(sbatch ${SLURM_ARGS} -J Delete_${set}_${DATED_NAME} ${depend} --parsable $SLSBIN/Delete.sl -p ${PROJECT_DIR})
if [ $? -ne 0 ] || [ "$JOB_DELETE" == "" ]; then
	(printf "FAILED!\n" 1>&2)
	exit 1
else
	(printf "%s Log @ %s\n" "${JOB_DELETE}" "${HOME}/slurm/Delete_GLNexus_${JOB_DELETE}.out" 1>&2)
fi

if [ ! -z ${SONGLIST} ] && [ -f ${SONGLIST} ]; then
	echo -e "\n************************************************************\nDavid's listening recommendation: \n"
	# to use the csv obtained directly from https://exportify.app/
	LINE=$((2 + RANDOM % $(($(cat ${SONGLIST} | wc -l)-1))))
	head -n $LINE ${SONGLIST} | tail -n 1 | sed 's/","/\t/g' | sed 's/^"//g' | sed 's/"$//g' | awk -F '\t' '{ print $2"\n"$4 }'
	head -n $LINE ${SONGLIST} | tail -n 1 | sed 's/","/\t/g' | sed 's/^"//g' | sed 's/"$//g' | awk -F '\t' '{ print $1 }' | sed 's/^spotify:track:/https:\/\/open.spotify.com\/track\//g'
	echo -e "************************************************************\nEnjoy! \n"
fi

exit 0