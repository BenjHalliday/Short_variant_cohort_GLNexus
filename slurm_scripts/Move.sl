#!/bin/bash
#SBATCH --job-name Move
#SBATCH --time	60:00
#SBATCH --mem	2G
#SBATCH --cpus-per-task	1
#SBATCH --error slurm/Move_GLNexus%j.out
#SBATCH --output slurm/Move_GLNexus%j.out

echo "Move on $(date) on $(hostname)"
echo "$0 $*"
#make sure the HCS is mounted on the node
if [ ! -z ${mount_script} ] && [ ! -z ${storage_share} ]; then
	${mount_script} ${storage_share}
fi

function usage {
echo -e "\
*************************************
*
* usage: $0 options:
*
*********************************
*
*   -h        Print full help/usage information.
*
* Required:
*   -p        Project directory - full path
*   -d        Destination - full path
* Optional:
*********************************
"
}

while getopts "p:d:h" OPTION; do 
	case $OPTION in 
		p)
			if [ ! -d ${OPTARG} ]; then
				(echo "FAIL: Directory ${OPTARG} does not exist." 1>&2)
				exit 1
			else
				PROJECT_DIR=${OPTARG}
			fi
			;;
		d)
			DESTINATION=${OPTARG}
			;;
		h)
			usage
			exit 1
			;;
		*)
			(echo "FAILURE: $0 ${OPTION} ${OPTARG} is not valid!" 1>&2)
			usage
			exit 1
			;;
	esac
done
mkdir -p ${DESTINATION}
cmd="rsync -rvP --exclude=*.done --exclude=*jobReSubmit.sh --exclude=*.txt --exclude=*GLnexus.DB* --exclude=*/FixVariants_GQ*_DP*/ --exclude=*/slurm/ ${PROJECT_DIR} ${DESTINATION}"
echo ${cmd}
eval ${cmd} || exit 1
touch ${PROJECT_DIR}/move.done
exit 0

