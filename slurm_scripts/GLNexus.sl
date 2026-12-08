#!/bin/bash
#GLNexus.sl

#SBATCH --job-name	JointCall
#SBATCH --time		1-00:00:00
#SBATCH --mem		60G
#SBATCH --cpus-per-task	6 # increase for larger numbers of samples - and perhaps memory as well (above 100 eg 24 or 48) - numbers less than 100 limit resource utilisation 
#SBATCH --error		slurm/Jointcall-%j.out
#SBATCH --output	slurm/Jointcall-%j.out

(echo "$(date) on $(hostname)" 1>&2)
(echo $0 $* 1>&2)

#make sure the HCS is mounted on the node
if [ ! -z ${mount_script} ] && [ ! -z ${storage_share} ]; then
	${mount_script} ${storage_share}
fi

if [ -f ${script_dir}/module_specifications.sh ]; then
	source ${script_dir}/module_specifications.sh
else
	echo -e "Could not find file ${script_dir}/module_specifications.sh. Quitting.... "
	exit 1
fi

set -o pipefail
function usage () {
echo -e "\
\nThis script is designed for aggregating variant calls from multiple individual gvcf files.
usage: $0 options:
-h             Print help/usage information.
Required:
-i [FILE]      Input list of gvcf files.
-o [DIRN]      Name for output file (full path, .bcf) for completed call. 
-b [FILE]      Bed file to restrict regions called eg whole chromosomes. If not provided
               the default file will be used:
               $bedfile
-r [FILE]      Reference fasta file. If not provided the default file will be used:
               ${REFA}
-k             Config file. If specified, any options in this config file will supercede other specified options.              
"
}
while getopts "i:b:r:o:k:h" OPTION; do
	case $OPTION in
    	i)
        	if [ ! -e ${OPTARG} ]; then
                (echo "FAIL: gvcf file $OPTARG does not exist!" 1>&2)
                exit 1
            fi
            export gvcflist=${OPTARG}
            (printf "%-22s%s\n" "gvcf file" $OPTARG 1>&2)
            ;;
        b)
            if [ ! -e ${OPTARG} ]; then # a bedfile containing regions to restrict the variant call (optional - default is /resource/bundles/hg38/GCA_000001405.15_GRCh38/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.bed)
                (echo "FAIL: Bed file $OPTARG does not exist!" 1>&2)
				exit 1
            fi
            export bedfile=${OPTARG}
            ;;
        r)
            if [ ! -e ${OPTARG} ]; then
                (echo "FAIL: Reference file $OPTARG does not exist!" 1>&2)
				exit 1
            fi
            export REFA=${OPTARG}
            ;;
        o)
        	output=${OPTARG}
        	;;
		k)
			if [ ! -f ${OPTARG} ]; then
				(echo "FAIL: Config file $OPTARG does not exist!" 1>&2)
			else
				source ${OPTARG}
			fi
			;;
        h)
            usage
            exit 0
            ;;
        *)
            (echo "FAILURE: $0 ${OPTION} ${OPTARG} is not valid!" 1>&2)
            usage
            exit 1
            ;;
    esac
done
# get the module names and versions from a module_specifications file
if [ -z ${output} ]; then
	(echo "FAIL: No out file name was specified!" 1>&2)
	exit 1
fi

if [ ! -f $bedfile ]; then
	(echo "FAIL: Bed file $bedfile does not exist!" 1>&2)
	exit 1
fi
if [ ! -f $REFA ]; then
	(echo "FAIL: Reference $REFA does not exist!" 1>&2)
	exit 1
fi

mkdir -p $(dirname ${output})

if [ ! -f ${output}.done ]; then
	scontrol update jobid=${SLURM_JOB_ID} name=${set}_$(basename ${output} .bcf)_GLNexus
# need to clear out any partially completed database if previous attempt did not finish
	if [ -d $(dirname ${output})/GLnexus.DB ]; then
		rm -r $(dirname ${output})/GLnexus.DB
	fi
	module purge
	module load ${glnexus}
	ulimit -Sn 65536
	# Sam: Use DeepVariantsWGS if SOURCECONFIG isn't set.
	cmd="$(which glnexus_cli) --config ${SOURCECONFIG:-DeepVariantWGS} --list $gvcflist --bed $bedfile --dir $(dirname ${output})/GLnexus.DB --trim-uncalled-alleles --mem-gbytes $(($SLURM_MEM_PER_NODE / 1024)) --threads $(nproc) > $output"
	echo "${cmd}"
	eval "${cmd}" || exit $?
	touch ${output}.done
fi
if [ ! -f ${output}.csi.done ]; then
	scontrol update jobid=${SLURM_JOB_ID} name=${set}_$(basename ${output} .bcf)_Index
	module purge
	module load ${bcftools}
	cmd="$(which bcftools) index ${output}"
	echo "${cmd}"
	eval "${cmd}" || exit $?
	touch ${output}.csi.done
fi
if [ ! -f $(dirname ${output})/$(basename ${output} .bcf)_ID.list.done ]; then
	scontrol update jobid=${SLURM_JOB_ID} name=${set}_$(basename ${output} .bcf)_IDList
	module purge
	module load ${bcftools}
	cmd="$(which bcftools) query -l ${output} > $(dirname ${output})/$(basename ${output} .bcf)_ID.list"
	echo "${cmd}"
	eval "${cmd}" || exit $?
	touch $(dirname ${output})/$(basename ${output} .bcf)_ID.list.done
fi
exit 0
