#!/bin/bash
#GLNexus.sl

#SBATCH --job-name	JointCall
#SBATCH --time		96:00:00
#SBATCH --mem		96G
#SBATCH --cpus-per-task	28 # increase for larger numbers of samples - and perhaps memory as well (above 100 eg 24 or 48) - numbers less than 100 limit resource utilisation 
#SBATCH --error		slurm/Jointcall-%j.out
#SBATCH --output	slurm/Jointcall-%j.out

(echo "$(date) on $(hostname)" 1>&2)
(echo $0 $* 1>&2)
set -o pipefail
#REFA=/resource/bundles/hg38/GCA_000001405.15_GRCh38/GCA_000001405.15_GRCh38_no_alt_plus_hs38d1_analysis_set.fna
#bedfile=/resource/bundles/hg38/GCA_000001405.15_GRCh38/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.bed
function usage () {
echo -e "\
\nThis script is designed for aggregating variant calls from multiple individual gvcf files.
usage: $0 options:
-h             Print help/usage information.
Required:
-i [FILE]      Input list of gvcf files.
-o [DIRN]      Name for output file (full path. .bcf) for completed call. 
-b [FILE]      Bed file to restrict regions called eg whole chromosomes. If not provided
               the default file will be used:
               $bedfile
-r [FILE]      Reference fasta file. If not provided the default file will be used:
               ${REFA}
"
}
while getopts "i:b:r:o:h" OPTION; do
	case $OPTION in
    	i)
        	if [ ! -e ${OPTARG} ]; then
                (echo "FAIL: gvcf file $OPTARG does not exist!" 1>&2)
                exit 1
            fi
            export gvcflist=${OPTARG}
            (printf "%-22s%s\n" "gvcf file" $OPTARG 1>&2)
            ;;
        n)
            export name=${OPTARG} # name for this joint call eg 2022_12_25_Variome_DeepVariant_GLNexus
            (printf "%-22s%s\n" "Name" $OPTARG 1>&2)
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
# if in same directory as the pipeline script then look for that first, otherwise can export from the pipeline script (that probably sources a config file)
if [ -f $EXEDIR/module_specifications.sh ]; then
	source $EXEDIR/module_specifications.sh
fi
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
	scontrol update jobid=${SLURM_JOB_ID} name=$(basename ${output} .bcf)_GLNexus
# need to clear out any partially completed database if previous attempt did not finish
	if [ -d $(dirname ${output})/GLnexus.DB ]; then
		rm -r $(dirname ${output})/GLnexus.DB
	fi
	module purge
	module load ${glnexus}
	ulimit -Sn 65536
	cmd="$(which glnexus_cli) --config DeepVariantWGS --list $gvcflist --bed $bedfile --dir $(dirname ${output})/GLnexus.DB --trim-uncalled-alleles --mem-gbytes $(($SLURM_MEM_PER_NODE / 1024)) --threads $(nproc) > $output"
	echo "${cmd}"
	eval "${cmd}" || exit $?
	touch ${output}.done
fi
if [ ! -f ${output}.csi.done ]; then
	scontrol update jobid=${SLURM_JOB_ID} name=$(basename ${output} .bcf)_Index
	module purge
	module load ${bcftools}
	cmd="$(which bcftools) index ${output}"
	echo "${cmd}"
	eval "${cmd}" || exit $?
	touch ${output}.csi.done
fi
if [ ! -f $(dirname ${output})/$(basename ${output} .bcf)_ID.list.done ]; then
	scontrol update jobid=${SLURM_JOB_ID} name=${name}_IDList
	module purge
	module load BCFtools
	cmd="$(which bcftools) query -l ${output} > $(dirname ${output})/$(basename ${output} .bcf)_ID.list"
	echo "${cmd}"
	eval "${cmd}" || exit $?
	touch $(dirname ${output})/$(basename ${output} .bcf)_ID.list.done
fi
exit 0
