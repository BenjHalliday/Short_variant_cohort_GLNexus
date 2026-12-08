#!/bin/bash
#SBATCH --job-name Delete
#SBATCH --time	20:00
#SBATCH --mem	2G
#SBATCH --cpus-per-task	1
#SBATCH --error slurm/Delete_GLNexus%j.out
#SBATCH --output slurm/Delete_GLNexus%j.out

echo "Move on $(date) on $(hostname)"
echo "$0 $*"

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
* Optional:
*********************************
"
}

while getopts "p:h" OPTION; do 
	case $OPTION in 
		p)
			if [ ! -d ${OPTARG} ]; then
				(echo "FAIL: Directory ${OPTARG} does not exist." 1>&2)
				exit 1
			else
				PROJECT_DIR=${OPTARG}
			fi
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
cmd="rm -r ${PROJECT_DIR}"
echo ${cmd}
eval ${cmd} || exit 1
exit 0

