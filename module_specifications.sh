export glnexus="glnexus/1.4.1"
export bcftools="bcftools/1.21"
export gatk4="gatk4/4.5.0.0"

# to avoid the libmamba "Could not set lock (Resource temporarily unavailable)" error when using containerised modules in slurm jobs
if [ ! -z ${SLURM_JOB_ID} ]; then
	MYTMPDIR=${TMPDIR}/${SLURM_JOB_ID}
	mkdir -p ${MYTMPDIR}
	export MAMBA_ROOT_PREFIX=${MYTMPDIR}
	export XDG_CACHE_HOME=${MYTMPDIR}
	export APPTAINER_TMPDIR=${MYTMPDIR}
	export APPTAINER_CACHEDIR=${MYTMPDIR}
fi
