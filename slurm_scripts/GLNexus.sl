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
REFA=/resource/bundles/hg38/GCA_000001405.15_GRCh38/GCA_000001405.15_GRCh38_no_alt_plus_hs38d1_analysis_set.fna
bedfile=/resource/bundles/hg38/GCA_000001405.15_GRCh38/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.bed
function usage () {
echo -e "\
\nThis script is designed for aggregating variant calls from multiple individual gvcf files.
usage: $0 options:
-h             Print help/usage information.
Required:
-i [FILE]      Input list of gvcf files.
-n [STRN]      Name for this call eg 2022_12_25_Variome_DeepVariant_GLNexus.

Optional:
-b [FILE]      Bed file to restrict regions called eg whole chromosomes. If not provided
               the default file will be used:
               $bedfile
-r [FILE]      Reference fasta file. If not provided the default file will be used:
               ${REFA}
-o [DIRN]      Directory name (full path) for completed call. If not provided the outputs 
               will remain in the working directory which will not be deleted.
"
}
while getopts "i:n:b:r:o:h" OPTION; do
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
        	finaldir=${OPTARG}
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

if [ ! -f $bedfile ]; then
	(echo "FAIL: Bed file $bedfile does not exist!" 1>&2)
	exit 1
fi
if [ ! -f $REFA ]; then
	(echo "FAIL: Reference $REFA does not exist!" 1>&2)
	exit 1
fi
wkdir=$SCRATCH/GLNexusJointCalls/$name 
#wkdir=/mnt/junk/GLNexusJointCalls/$name 

mkdir -p $wkdir
#mkdir -p $wkdir/PrimaryCall
#mkdir -p $wkdir/SplitMultiallelics

if [ ! -f $wkdir/$name.bcf.done ]; then
	scontrol update jobid=${SLURM_JOB_ID} name=${name}_GLNexus
# need to clear out any partially completed database if previous attempt did not finish
	if [ -d $wkdir/GLnexus.DB ]; then
		rm -r $wkdir/GLnexus.DB
	fi
	module purge
	module load GLNexus/1.4.1
	ulimit -Sn 65536
	cmd="LD_PRELOAD=/usr/lib/x86_64-linux-gnu/libjemalloc.so $(which glnexus_cli) --config DeepVariantWGS --list $gvcflist --bed $bedfile --dir $wkdir/GLnexus.DB --trim-uncalled-alleles --mem-gbytes $(($SLURM_MEM_PER_NODE / 1024)) --threads $(nproc) > $wkdir/$name.bcf"
	echo "${cmd}"
	eval "${cmd}" || exit $?
	touch $wkdir/$name.bcf.done
fi
if [ ! -f $wkdir/${name}.bcf.csi.done ]; then
	scontrol update jobid=${SLURM_JOB_ID} name=${name}_Index
	module purge
	module load BCFtools
	cmd="$(which bcftools) index $wkdir/$name.bcf"
	echo "${cmd}"
	eval "${cmd}" || exit $?
	touch $wkdir/${name}.bcf.csi.done
fi
if [ ! -f $wkdir/${name}_ID.list.done ]; then
	scontrol update jobid=${SLURM_JOB_ID} name=${name}_IDList
	module purge
	module load BCFtools
	cmd="$(which bcftools) query -l $wkdir/$name.bcf > $wkdir/${name}_ID.list"
	echo "${cmd}"
	eval "${cmd}" || exit $?
	touch $wkdir/${name}_ID.list.done
fi
if [ ! -f $wkdir/${name}.vcf.gz.done ]; then
	scontrol update jobid=${SLURM_JOB_ID} name=${name}_vcf
	module purge
	module load BCFtools
	cmd="bcftools view --write-index=tbi -Oz -o $wkdir/${name}.vcf.gz $wkdir/$name.bcf"
	echo "${cmd}"
	eval "${cmd}" || exit $?
	touch $wkdir/${name}.vcf.gz.done
fi
if [ ! -z ${finaldir} ] && [ ! -f ${wkdir}/Transfer.done ]; then
	mkdir -p ${finaldir}
	scontrol update jobid=${SLURM_JOB_ID} name=${name}_Transfer
	mkdir -p ${finaldir}
	cmd="rsync -avP --exclude=*.done --exclude=*.DB ${wkdir} ${finaldir}"
	echo "${cmd}"
	eval "${cmd}" || exit $?
	touch $wkdir/Transfer.done 
	rm -r ${wkdir}
fi
exit 0










if [ ! -f $wkdir/$name.vcf.gz.done ]; then
	scontrol update jobid=${SLURM_JOB_ID} name=${name}_Norm
	module purge
	module load BCFtools
	# don't atomize or split yet
	cmd="$(which bcftools) norm --fasta-ref ${REFA} --threads 4 $wkdir/$name.bcf | $(which bcftools) +fill-tags -Oz -o $wkdir/PrimaryCall/$name.vcf.gz -- -t TYPE,FORMAT/VAF"
	echo "${cmd}"
	eval "${cmd}" || exit $?
	touch $wkdir/$name.vcf.gz.done
fi
if [ ! -f $wkdir/$name.vcf.gz.tbi.done ]; then
	scontrol update jobid=${SLURM_JOB_ID} name=${name}_Index
	module purge
	module load BCFtools
	cmd="$(which bcftools) index -t $wkdir/PrimaryCall/$name.vcf.gz"
	echo "${cmd}"
	eval "${cmd}" || exit $?
	touch $wkdir/$name.vcf.gz.tbi.done
fi
if [ ! -f $wkdir/${name}_Split.vcf.gz.done ]; then
	scontrol update jobid=${SLURM_JOB_ID} name=${name}_Split
	module purge
	module load BCFtools
	cmd="$(which bcftools) norm -m -any --fasta-ref ${REFA} --threads 4 $wkdir/$name.bcf | $(which bcftools) +fill-tags -Oz -o $wkdir/SplitMultiallelics/${name}_Split.vcf.gz -- -t TYPE,FORMAT/VAF"
	echo "${cmd}"
	eval "${cmd}" || exit $?
	touch $wkdir/${name}_Split.vcf.gz.done
fi
if [ ! -f $wkdir/${name_Split}.vcf.gz.tbi.done ]; then
	scontrol update jobid=${SLURM_JOB_ID} name=${name}_Split_Index
	module purge
	module load BCFtools
	cmd="$(which bcftools) index -t $wkdir/SplitMultiallelics/${name}_Split.vcf.gz"
	echo "${cmd}"
	eval "${cmd}" || exit $?
	touch $wkdir/${name}_Split.vcf.gz.tbi.done
fi
