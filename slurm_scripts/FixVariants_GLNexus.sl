#!/bin/bash
#SBATCH --job-name FixVariants
#SBATCH --time	4-00:00:00
#SBATCH --mem	24G
#SBATCH --cpus-per-task	12
#SBATCH --error slurm/FixVariants_%j.out
#SBATCH --output slurm/FixVariants_%j.out

(echo "$(date) on $(hostname)" 1>&2)
(echo $0 $* 1>&2)

if [ -f ${script_dir}/module_specifications.sh ]; then
	source ${script_dir}/module_specifications.sh
else
	echo -e "Could not find file ${script_dir}/module_specifications.sh. Quitting.... "
	exit 1
fi

function usage {
(echo -e "\

This script is designed to take the .bcf output from GLNexus for a cohort of samples and do the following:
Left-align and split multiallelic variants.
Attempt to correct the allele frequencies for the MONOALLELIC variants produced by GLNexus.
Attempt to correct the allele frequencies for some classes of non-called variants (overlapping variants and unrepresented overlapping deletions)
Fix the ploidy of the true X and Y chromosomes in XY, X0, XXY, XYY individuals (assuming original DeepVariant call was made \"haploid aware\").
Genotype quality filtering, based on minimum genotype quality (GQ) and/or minimum depth DP, for an individual (optional).
Add AC, AN that are not originally added by GLNexus, as well as a collection of other useful tags.

usage: $0 options:
Required:
-i [FILE]      Input file - bcf
-o             Name for output file .vcf.gz filename only - intermediate files will be remain in the directory for perusal.
-r             Reference sequence file.
Optional
-s [FILE]      File containing sample ID and sex chromosomes (options XX,XY,XXY,XYY,X0). Note that XXX will not be properly corrected.
               Specifying this file will trigger ploidy correction for hemizygous regions.
-p [FILE]      File containing regional ploidies for different sex chromosomes.
-m             \"Fix\" MONOALLELIC calls for AF calculations - changes \".\" alleles to 0 so they are counted, but they are not necessarily reference.
-u             \"FIX\" unrepresented overlapping deletions-  changes \".\" alleles to 0 so they are counted, but they are not necessarily reference.
-v             \"FIX\" overlapping variants -  changes \".\" alleles to 0 so they are counted, but they are not necessarily reference.
-d [INT]       MinDepth, below which to convert genotype to missing
-g [INT]       MinGQ, below which to convert genotype to missing
-t             Recalculate AF after other fixes and add tags: AN,AC,AC_Hom,AC_Het,AC_Hemi,TYPE,FORMAT/VAF
-x             Calculate further tags: numhomalt, numhet, numhemi, numhomalt_XX, numhomalt_XY, numhet_XX, numhet_XY, numhemi_XX,numhemi_XY
-b             Regions - useful to quickly see how the script manages problem variants by restricting to a small region
-k             Config - some of the options can be specified in a config file - specify the full path here. Any options specified in this file will
               supercede options specified here.
" 1>&2)
}
while getopts "s:i:p:o:r:muvtxd:g:b:k:h" OPTION; do 
	case $OPTION in 
		i)
			if [ ! -e ${OPTARG} ]; then
				(echo "FAIL: Input file $OPTARG does not exist!" 1>&2)
				# Print out input usage section.
				usage | head -n 15 | tail -n 2
				exit 1
			else
				INPUT=${OPTARG}
			fi
			;;
		p)
			if [ ! -e ${OPTARG} ]; then
				(echo "FAIL: Ploidy and sex definition file $OPTARG does not exist!" 1>&2)
				# Print out input usage section.
				usage | head -n 15 | tail -n 2
				exit 1
			else
				PLOIDY_FILE=${OPTARG}
			fi
			;;
		r)
			if [ ! -e ${OPTARG} ]; then
				(echo "FAIL: Reference file ${OPTARG} does not exist!" 1>&2)
				# Print out input usage section.
				usage | head -n 15 | tail -n 2
				exit 1
			else
				REFA=${OPTARG}
			fi
			;;
		s)
			if [ ! -e ${OPTARG} ]; then
				(echo "FAIL: Sample ID and sex file $OPTARG does not exist!" 1>&2)
				# Print out input usage section.
				usage | head -n 15 | tail -n 2
				exit 1
			else
				SAMPLE_FILE=${OPTARG}
			fi
			;;
		b)
			REGIONS="-R ${OPTARG}"
			;;
        o)
			OUTPUT=${OPTARG}
			;;
        d)
			MINDP=${OPTARG}
			;;
        g)
			MINGQ=${OPTARG}
			;;
		k)
			if [ ! -f ${OPTARG} ]; then
				(echo "FAIL: Config file $OPTARG does not exist!" 1>&2)
			else
				source ${OPTARG}
			fi
			;;
		m)
			FIXMONOALLELICS="yes"
			;;
		u)
			FIXUOD="yes"
			;;
		v)
			FIXOV="yes"
			;;
		t)
			RECAL="yes"
			;;
		x)
			EXTAGS="yes"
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

if [ -z ${INPUT} ]; then
	echo "Input file not specified"
	exit 1
fi
NAME=$(basename ${INPUT} .bcf)
if [ -z ${OUTPUT} ]; then
        echo "Output file not specified"
        exit 1
fi
if [ ! -z ${SAMPLE_FILE} ]; then
	if [ -z ${PLOIDY_FILE} ]; then
		echo "Ploidy region file not specified"
        exit 1
	fi
fi
if [ -z ${REFA} ]; then
        echo "Reference file not specified"
        exit 1
fi
#if MINGQ or MINDP have not been set, set them to 0
if [ -z $MINGQ ]; then
	MINGQ=0
fi
if [ -z $MINDP ]; then
	MINDP=0
fi

set -o pipefail

WKDIR=${PROJECT_DIR}/FixVariants_GQ${MINGQ}_DP${MINDP}
mkdir -p ${WKDIR}

if ! timeout 90 bash -c "module load ${bcftools}"
then
	echo "Unable to load ${bcftools} on $(hostname)" | tee -a ~/module_failure.txt
	exit 1
fi

# Load the actual module.
# Can't do this in a function or subshell because then the module isn't loaded in "this" environment.
module load ${bcftools}
module list



## split next so that called alleles can only be 0 or 1 - simplifies later fixes if all lines "biallelic" 
# split the multiallelic variants, where there are overlaps use 0 instead of missing - to improve the accuracy of AC,AF,AN calculations
# need to split in the same command as norm alone (which will only left-align) otherwise you get some illegal variant descriptions
TMP_OUTPUT=${WKDIR}/${NAME}_Norm.bcf
if [ ! -f ${TMP_OUTPUT}.done ]; then
	scontrol update jobid=${SLURM_JOB_ID} name=Fix_${set}_${NAME}_SPLIT
	CMD="$(which bcftools) norm -m - --multi-overlaps 0 ${REGIONS} --fasta-ref ${REFA} --threads 12 ${INPUT} -Ou -o ${TMP_OUTPUT}" 
	echo ${CMD}
	eval ${CMD} || exit 1
	touch ${TMP_OUTPUT}.done
fi
INPUT=${TMP_OUTPUT}

# see https://github.com/dnanexus-rnd/GLnexus/wiki/Reading-GLnexus-pVCFs for discussion of how GLNexus represents overlapping variants
#MONOALLELICS - make the "missing" calls 0 (officially reference but here to signify that another allele exists at this position for counting accurately)
if [[ ${FIXMONOALLELICS} == "yes" ]]; then
	TMP_OUTPUT=${WKDIR}/${NAME}_FM.bcf
	if [ ! -f ${TMP_OUTPUT}.done ]; then
		scontrol update jobid=${SLURM_JOB_ID} name=Fix_${set}_${NAME}_MONO
		CMD="$(which bcftools) +setGT --threads 12 ${INPUT} -- -t q -n 0 -i 'FMT/GT=\"./.\" & FMT/GQ >= $MINGQ & FMT/DP >= $MINDP & FMT/RNC=\"11\"' | $(which bcftools) +setGT --threads 12 -o ${TMP_OUTPUT} -Ou -- -t q -n c:'1/0' -i '(FMT/GT=\"./1\" & FMT/RNC=\"1.\") | (FMT/GT=\"1/.\" & FMT/RNC=\".1\" ) & FMT/GQ >= $MINGQ & FMT/DP >= $MINDP'"
		echo ${CMD}
		eval ${CMD} || exit 1
		touch ${TMP_OUTPUT}.done
	fi
	INPUT=${TMP_OUTPUT}
	if [ -z ${RETAIN} ]; then
		if [ -f ${WKDIR}/${NAME}_Norm.bcf ]; then 
			rm ${WKDIR}/${NAME}_Norm.bcf
		fi
	fi
fi

#unrepresented overlapping deletions (FMT/RNC -) - make the "missing" calls 0 (officially reference but here to signify that another allele exists at this position for counting accurately)
if [[ ${FIXUOD} == "yes" ]]; then
	TMP_OUTPUT=${WKDIR}/${NAME}_OL.bcf
	if [ ! -f ${TMP_OUTPUT}.done ]; then
		scontrol update jobid=${SLURM_JOB_ID} name=Fix_${set}_${NAME}_OVERLAPS
		CMD="$(which bcftools) +setGT --threads 12 ${INPUT} -- -t q -n 0 -i 'FMT/GT=\"./.\" & FMT/RNC=\"--\"' | $(which bcftools) +setGT --threads 12 -- -t q -n c:'0/1' -i '(FMT/GT=\"./1\" & FMT/RNC=\"-.\") | (FMT/GT=\"1/.\" & FMT/RNC=\".-\")' | $(which bcftools) +setGT --threads 12 -o ${TMP_OUTPUT} -Ou -- -t q -n c:'0/0' -i '(FMT/GT=\"./0\" & FMT/RNC=\"-.\") | (FMT/GT=\"O/.\" & FMT/RNC=\".-\")'"
		echo ${CMD}
		eval ${CMD} || exit 1
		touch ${TMP_OUTPUT}.done
	fi
	INPUT=${TMP_OUTPUT}
	if [ -z ${RETAIN} ]; then
		if [ -f ${WKDIR}/${NAME}_Norm.bcf ]; then 
			rm ${WKDIR}/${NAME}_Norm.bcf
		fi
		if [ -f ${WKDIR}/${NAME}_FM.bcf ]; then 
			rm ${WKDIR}/${NAME}_FM.bcf
		fi
	fi
fi

#Overlapping variants (FMT/RNC O)  - make the "missing" calls 0 (officially reference but here to signify that another allele exists at this position for counting accurately)
# - ?GQ ?DP - OO and O. entries always seem to have a missing "." FMT/GQ entry, but do have a FMT/DP entry (heterozygote missing have one AD entry for the non-missing allele).
# it seems heterozygotes are all GT=./1 RNC=O. but have included 1/. genotypes just in case. Represent as GT 0/1 when fixed (rather than 1/0)
if [[ ${FIXOV} == "yes" ]]; then
	TMP_OUTPUT=${WKDIR}/${NAME}_OD.bcf
	if [ ! -f ${TMP_OUTPUT}.done ]; then
		scontrol update jobid=${SLURM_JOB_ID} name=Fix_${set}_${NAME}_OVERLAPS
		CMD="$(which bcftools) +setGT --threads 12 ${INPUT} -- -t q -n 0 -i 'FMT/GT=\"./.\" & FMT/RNC=\"OO\"' | $(which bcftools) +setGT --threads 12 -- -t q -n c:'0/1' -i '(FMT/GT=\"./1\" & FMT/RNC=\"O.\") | (FMT/GT=\"1/.\" & FMT/RNC=\".O\")' | $(which bcftools) +setGT --threads 12 -o ${TMP_OUTPUT} -Ou -- -t q -n c:'0/0' -i '(FMT/GT=\"./0\" & FMT/RNC=\"O.\") | (FMT/GT=\"0/.\" & FMT/RNC=\".O\")'"
		echo ${CMD}
		eval ${CMD} || exit 1
		touch ${TMP_OUTPUT}.done
	fi
	INPUT=${TMP_OUTPUT}
	if [ -z ${RETAIN} ]; then
		if [ -f ${WKDIR}/${NAME}_Norm.bcf ]; then 
			rm ${WKDIR}/${NAME}_Norm.bcf
		fi
		if [ -f ${WKDIR}/${NAME}_FM.bcf ]; then 
			rm ${WKDIR}/${NAME}_FM.bcf
		fi
		if [ -f ${WKDIR}/${NAME}_OL.bcf ]; then 
			rm ${WKDIR}/${NAME}_OL.bcf
		fi
	fi
fi
#now fix the ploidy based on regions and sex chromosomes - this assumes that the DeepVariant post-process step was run on the individual samples in a "haploid aware" manner 
# requires DeepVariant 1.6 with modifications when running the postprocess_variants command:
# the use of a bed file specifying pseudoautosomal regions in "haploid" chromosomes --par_regions_bed PAR.bed
# specification of which chromosomes are haploid in the individual eg --haploid_contigs "chrX,chrY" for XY; --haploid_contigs "chrX" for XYY, X0, and --haploid_contigs "chrY" for XXY
#
# The haploid_contigs option in Deepvariant does not actually produce hemizygous genotypes, but rather forces homozygosity in the specified regions and sex for any heterozygous calls in those regions - presumably using the genotype likelihoods to determine the best allele to make homozygous
# The haploid_contigs DeepVariant option is still desirable because the following bcftools fixploidy plugin doesn't make a sensible choice about which allele to make hemizygous in the next step - it simply chooses the first one in the genotype, which will almost always be the ref allele in an erroneous heterozygote call.
if [ ! -z ${SAMPLE_FILE} ]; then
	TMP_OUTPUT=${WKDIR}/${NAME}_FP.bcf
	if [ ! -f ${TMP_OUTPUT}.done ]; then
		scontrol update jobid=${SLURM_JOB_ID} name=Fix_${set}_${NAME}_PLOIDY
		CMD="$(which bcftools) +fixploidy --threads 12 ${INPUT} -o ${TMP_OUTPUT} -Ou -- -s ${SAMPLE_FILE} -d 2 -t GT -p ${PLOIDY_FILE}"
		echo ${CMD}
		eval ${CMD} || exit 1
		touch ${TMP_OUTPUT}.done
	fi
	INPUT=${TMP_OUTPUT}
	if [ -z ${RETAIN} ]; then
		if [ -f ${WKDIR}/${NAME}_Norm.bcf ]; then 
			rm ${WKDIR}/${NAME}_Norm.bcf
		fi
		if [ -f ${WKDIR}/${NAME}_FM.bcf ]; then 
			rm ${WKDIR}/${NAME}_FM.bcf
		fi
		if [ -f ${WKDIR}/${NAME}_OL.bcf ]; then 
			rm ${WKDIR}/${NAME}_OL.bcf
		fi
		if [ -f ${WKDIR}/${NAME}_OD.bcf ]; then 
			rm ${WKDIR}/${NAME}_OD.bcf
		fi
	fi
fi

# do this after other fixes but before calculation of metrics - it could interfere with other fixes
# do some quality filtering on GQ and DP if you wish - for any individual mark the genotype as missing if below threshold
# Note this will filter called/fixed genotypes for MONOALLELIC variants (which have GQ and DP entries) and "unrepresented overlapping deletions (RNC -), which have DP and GQ entries, but only depth for "Overlapping variants (RNC O), which have DP entries but missing "." GQ entries. 
if [[ $MINGQ -gt 0 ]] || [[ $MINDP -gt 0 ]]; then 
	TMP_OUTPUT=${WKDIR}/${NAME}_FL.bcf
	if [ ! -f ${TMP_OUTPUT}.done ]; then
		scontrol update jobid=${SLURM_JOB_ID} name=Fix_${set}_${NAME}_FILTER
		CMD="$(which bcftools) +setGT --threads 12 ${INPUT} -o ${TMP_OUTPUT} -Ou -- -t q -n . -i 'FMT/DP < $MINDP | FMT/GQ < $MINGQ'"
		echo ${CMD}
		eval ${CMD} || exit 1
		touch ${TMP_OUTPUT}.done
	fi
	INPUT=${TMP_OUTPUT}
	if [ -z ${RETAIN} ]; then
		if [ -f ${WKDIR}/${NAME}_Norm.bcf ]; then 
			rm ${WKDIR}/${NAME}_Norm.bcf
		fi
		if [ -f ${WKDIR}/${NAME}_FM.bcf ]; then 
			rm ${WKDIR}/${NAME}_FM.bcf
		fi
		if [ -f ${WKDIR}/${NAME}_OL.bcf ]; then 
			rm ${WKDIR}/${NAME}_OL.bcf
		fi
		if [ -f ${WKDIR}/${NAME}_OD.bcf ]; then 
			rm ${WKDIR}/${NAME}_OD.bcf
		fi
		if [ -f ${WKDIR}/${NAME}_FP.bcf ]; then 
			rm ${WKDIR}/${NAME}_FP.bcf
		fi
	fi
fi

# Fix tags - recalculate AF after any modifications above, and also enter these other tags
if [[ ${RECAL} == "yes" ]]; then 
	TMP_OUTPUT=${WKDIR}/${NAME}_Ftags.bcf
	if [ ! -f ${TMP_OUTPUT}.done ]; then
		if [ ! -z ${SAMPLE_FILE} ]; then
			SAMPLES="-S ${SAMPLE_FILE}"
		fi
		scontrol update jobid=${SLURM_JOB_ID} name=Fix_${set}_${NAME}_TAGS
		CMD="$(which bcftools) +fill-tags --threads 12 ${INPUT} -Ou -o ${TMP_OUTPUT} -- ${SAMPLES} -t AF,AN,AC,AC_Hom,AC_Het,AC_Hemi,TYPE,FORMAT/VAF"
		echo ${CMD}
		eval ${CMD} || exit 1
		touch ${TMP_OUTPUT}.done
	fi
	INPUT=${TMP_OUTPUT}
	if [ -z ${RETAIN} ]; then
		if [ -f ${WKDIR}/${NAME}_Norm.bcf ]; then 
			rm ${WKDIR}/${NAME}_Norm.bcf
		fi
		if [ -f ${WKDIR}/${NAME}_FM.bcf ]; then 
			rm ${WKDIR}/${NAME}_FM.bcf
		fi
		if [ -f ${WKDIR}/${NAME}_OL.bcf ]; then 
			rm ${WKDIR}/${NAME}_OL.bcf
		fi
		if [ -f ${WKDIR}/${NAME}_OD.bcf ]; then 
			rm ${WKDIR}/${NAME}_OD.bcf
		fi
		if [ -f ${WKDIR}/${NAME}_FP.bcf ]; then 
			rm ${WKDIR}/${NAME}_FP.bcf
		fi
		if [ -f ${WKDIR}/${NAME}_FL.bcf ]; then 
			rm ${WKDIR}/${NAME}_FL.bcf
		fi
	fi

	# Calculate some further useful tags numhomalt, numhet, numhemi, numhomalt_XX, numhomalt_XY, numhet_XX, numhet_XY, numhemi_XX,numhemi_XY
	# final step so final output as gz compressed vcf, with tbi index
	if [[ ${EXTAGS} == "yes" ]]; then 
		TMP_OUTPUT=${WKDIR}/${NAME}_Xtags.bcf
		if [ ! -f ${TMP_OUTPUT}.done ]; then
			scontrol update jobid=${SLURM_JOB_ID} name=Fix_${set}_${NAME}_TAGS2
			if [ ! -z ${SAMPLE_FILE} ]; then
				Num_males=$(grep " XY$" ${SAMPLE_FILE} | wc -l)
				Num_females=$(grep " XX$" ${SAMPLE_FILE} | wc -l)
				if [ ${Num_males} -gt 0 ] && [ ${Num_females} -gt 0 ]; then
					CMD="$(which bcftools) +fill-tags --threads 12  ${INPUT} -Ou -o ${TMP_OUTPUT} -- -t 'numhomalt=AC_Hom/2','numhomalt_XX=AC_Hom_XX/2','numhomalt_XY=AC_Hom_XY/2','numhet=AC_Het','numhet_XX=AC_Het_XX','numhet_XY=AC_Het_XY','numhemi=AC_Hemi','numhemi_XX=AC_Hemi_XX','numhemi_XY=AC_Hemi_XY'"
					# if there are no XY individuals in your cohort then you need to use this command - excludes the calculations for XY samples - otherwise it crashes because there is no AC_XY entry in the header 
				elif [ ${Num_females} -gt 0 ]; then
					CMD="$(which bcftools) +fill-tags --threads 12  ${INPUT} -Ou -o ${TMP_OUTPUT} -- -t 'numhomalt=AC_Hom/2','numhomalt_XX=AC_Hom_XX/2','numhet=AC_Het','numhet_XX=AC_Het_XX','numhemi=AC_Hemi','numhemi_XX=AC_Hemi_XX'"
				elif [ ${Num_males} -gt 0 ]; then
					CMD="$(which bcftools) +fill-tags --threads 12  ${INPUT} -Ou -o ${TMP_OUTPUT} -- -t 'numhomalt=AC_Hom/2','numhomalt_XY=AC_Hom_XY/2','numhet=AC_Het','numhet_XY=AC_Het_XY','numhemi=AC_Hemi','numhemi_XY=AC_Hemi_XY'"
				else
					CMD="$(which bcftools) +fill-tags --threads 12  ${INPUT} -Ou -o ${TMP_OUTPUT} -- -t 'numhomalt=AC_Hom/2','numhet=AC_Het','numhemi=AC_Hemi'"
				fi
			else
				CMD="$(which bcftools) +fill-tags --threads 12  ${INPUT} -Ou -o ${TMP_OUTPUT} -- -t 'numhomalt=AC_Hom/2','numhet=AC_Het','numhemi=AC_Hemi'"
			fi
			echo ${CMD}
			eval ${CMD} || exit 1
			touch ${TMP_OUTPUT}.done
		fi
		INPUT=${TMP_OUTPUT}
		if [ -z ${RETAIN} ]; then
			if [ -f ${WKDIR}/${NAME}_Norm.bcf ]; then 
				rm ${WKDIR}/${NAME}_Norm.bcf
			fi
			if [ -f ${WKDIR}/${NAME}_FM.bcf ]; then 
				rm ${WKDIR}/${NAME}_FM.bcf
			fi
			if [ -f ${WKDIR}/${NAME}_OL.bcf ]; then 
				rm ${WKDIR}/${NAME}_OL.bcf
			fi
			if [ -f ${WKDIR}/${NAME}_OD.bcf ]; then 
				rm ${WKDIR}/${NAME}_OD.bcf
			fi
			if [ -f ${WKDIR}/${NAME}_FP.bcf ]; then 
				rm ${WKDIR}/${NAME}_FP.bcf
			fi
			if [ -f ${WKDIR}/${NAME}_FL.bcf ]; then 
				rm ${WKDIR}/${NAME}_FL.bcf
			fi
			if [ -f ${WKDIR}/${NAME}_Ftags.bcf ]; then 
				rm ${WKDIR}/${NAME}_Ftags.bcf
			fi
		fi
	fi
fi
if [ ! -f ${OUTPUT}.done ]; then
	scontrol update jobid=${SLURM_JOB_ID} name=Fix_${set}_${NAME}_Final
	CMD="$(which bcftools) view --threads 12 -Wtbi ${INPUT} -Oz -o ${OUTPUT}"
	echo ${CMD}
	eval ${CMD} || exit 1
	touch ${OUTPUT}.done
	if [ -z ${RETAIN} ]; then
		if [ -f ${WKDIR}/${NAME}_Norm.bcf ]; then 
			rm ${WKDIR}/${NAME}_Norm.bcf
		fi
		if [ -f ${WKDIR}/${NAME}_FM.bcf ]; then 
			rm ${WKDIR}/${NAME}_FM.bcf
		fi
		if [ -f ${WKDIR}/${NAME}_OL.bcf ]; then 
			rm ${WKDIR}/${NAME}_OL.bcf
		fi
		if [ -f ${WKDIR}/${NAME}_OD.bcf ]; then 
			rm ${WKDIR}/${NAME}_OD.bcf
		fi
		if [ -f ${WKDIR}/${NAME}_FP.bcf ]; then 
			rm ${WKDIR}/${NAME}_FP.bcf
		fi
		if [ -f ${WKDIR}/${NAME}_FL.bcf ]; then 
			rm ${WKDIR}/${NAME}_FL.bcf
		fi
		if [ -f ${WKDIR}/${NAME}_Ftags.bcf ]; then 
			rm ${WKDIR}/${NAME}_Ftags.bcf
		fi
		if [ -f ${WKDIR}/${NAME}_Xtags.bcf ]; then 
			rm ${WKDIR}/${NAME}_Xtags.bcf
		fi
	fi
fi
exit 0
