#!/bin/bash
# mendelviol.sl
# this slurm batch script provides a table of mendelian violations for every trio that is present in a vcf. It requires access to a pedigree file that includes all individuals in the vcf - this file can include other individuals as well.
# suggest rewriting this so that it can be a stand alone script for use on any vcf and ped file - needs arguments for input, ped file, perhaps depth and quality, write the output file to the same directory as the input vcf
# so that it can be used in the Variant Call script, or independently
#SBATCH --job-name	MendelViol
#SBATCH --time		1-00:00:00
#SBATCH --mem		14G
#SBATCH --cpus-per-task	2
#SBATCH --error		slurm/mendelviol-%j.out
#SBATCH --output	slurm/mendelviol-%j.out

echo "$(date) on $(hostname)"

function usage () {
echo -e "\

This script runs GATK (Picard) FindMendelianViolations over a multisample vcf, and requires a pedigree file to identify trios. 
It produces a table of violations, and can produce vcf data for each trio that is in the pedigree file and vcf (if requested).
The pedigree parser for the individual trios does not handle pedigree entries with \"0\" for parents - so you need a separate file
just describing the trios (one line for each) if you want to output VCFs for individual trios.

usage: $0 options:
Required:
-i             Input file - vcf, vcf.gz
-o             Name for output directory (include the full path). 
               If DP and GQ values are set they will be appended to this name.
               The output filename will be based on the input filename and appended
               with \"_MendelianViolations\" and the GQ and DP values (if set) with a .txt extension.
-p             Pedigree file for cohort in the multisample vcf.
-m             File specifying the modules to use.
-d             Depth threshold for variant inclusion.
-g             Genotype Quality threshold for variant inclusion.
-a             Assembly (hg38 or GRCh38 or hg19 or GRCh37). This is required to fix the XPAR regions.
-t             Output VCFs with Mendelian violations for each trio.
"
}
while getopts "i:o:p:m:d:g:a:th" OPTION; do 
	case $OPTION in 
		i)
			if [ ! -e ${OPTARG} ]; then
				(echo "FAIL: Input file $OPTARG does not exist!" 1>&2)
				exit 1
			else
				INPUT=${OPTARG}
			fi
			;;
		p)
			if [ ! -e ${OPTARG} ]; then
				(echo "FAIL: Pedigree file $OPTARG does not exist!" 1>&2)
				exit 1
			else
				PEDFILE=${OPTARG}
			fi
			;;
		m)
			if [ ! -f ${OPTARG} ]; then
				(echo "FAIL: Module specification file $OPTARG does not exist!" 1>&2)
				exit 1
			else
				MODULE_SPECS=${OPTARG}
			fi
			;;
        o)
			OUTDIR=${OPTARG}
			;;
		d)
			DP=${OPTARG}
			;;
		g)
			GQ=${OPTARG}
			;;
		a)
			if [ ${OPTARG} == "hg38" ] || [ ${OPTARG} == "GRCh38" ] || [ ${OPTARG} == "hg19" ] || [ ${OPTARG} == "GRCh37" ]; then
				ASSEMBLY="${OPTARG}"
			else
				(echo "FAILURE: ${OPTARG} is not one of the recognised assemblies: hg38, GRCh38, hg19, GRCh37." 1>&2)
				exit 1
			fi
			;;
		t)
			OUTPUT_TRIO_VCFS="yes"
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
# get the module names and versions from a module_specifications file
# if in same directory as the pipeline script then look for that first, otherwise can export from the pipeline script (that probably sources a config file)
if [ -z ${MODULE_SPECS} ]; then
	echo "No file to specify modules was provided."
	exit 1
else	
	source ${MODULE_SPECS}
fi
if [ -z ${INPUT} ]; then
	echo "No input file was provided."
	exit 1
fi
if [ -z ${OUTDIR} ]; then
	echo "No output directory name was provided."
	exit 1
fi
if [ -z ${ASSEMBLY} ]; then
	echo "No assembly was specified."
	exit 1
fi
if [ ${ASSEMBLY} == "hg38" ] || [ ${ASSEMBLY} == "GRCh38" ]; then
	XPAR1="chrX:10001-2781479"
	XPAR2="chrX:155701383-156030895"
elif [ ${ASSEMBLY} == "hg19" ] || [ ${ASSEMBLY} == "GRCh37" ]; then
	XPAR1="X:1-2699520"
	XPAR2="X:154931044-155260560"
fi
if [ ! -z ${DP} ]; then
	DPA="-DP ${DP}"
	DPB="_DP${DP}"
fi
if [ ! -z ${GQ} ]; then
	GQA="-GQ ${GQ}"
	GQB="_GQ${GQ}"
fi
OUTDIR=${OUTDIR}/MendelianViolations
OUTPUT=${OUTDIR}/$(basename ${INPUT} .vcf.gz)_MendelianViolations${DPB}${GQB}.tsv

if [[ ${OUTPUT_TRIO_VCFS} == "yes" ]]; then
	mkdir -p ${OUTDIR}/denovo_trios
	TRIO_VCFS="--VCF_DIR ${OUTDIR}/denovo_trios"
else 
	mkdir -p ${OUTDIR}
fi
if [ ! -f ${OUTPUT}.done ]; then
	scontrol update jobid=${SLURM_JOB_ID} jobname=${set}_$(basename ${OUTPUT} .tsv)
	module purge
	module load ${gatk4}
	# added the --PSEUDO_AUTOSOMAL_REGIONS options as the defaults used by this tool are incorrect for GRCh37 - the initial --PSEUDO_AUTOSOMAL_REGIONS null  is required to remove the default values rather than just add extra regions
	cmd="gatk --java-options -Xmx12g FindMendelianViolations -I ${INPUT} -PED ${PEDFILE} -O ${OUTPUT} --PSEUDO_AUTOSOMAL_REGIONS null --PSEUDO_AUTOSOMAL_REGIONS ${XPAR1} --PSEUDO_AUTOSOMAL_REGIONS ${XPAR2} $DPA $GQA ${TRIO_VCFS}" # --SKIP_CHROMS chrX --SKIP_CHROMS chrY
	echo $cmd
	eval $cmd || exit 1$?
	touch ${OUTPUT}.done
fi

exit 0
