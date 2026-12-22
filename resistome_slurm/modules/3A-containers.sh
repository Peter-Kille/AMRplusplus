#!/bin/bash
#SBATCH --nodes=1              # number of nodes to use
#SBATCH --tasks-per-node=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32000            # in megabytes, unless unit explicitly stated
#SBATCH --time=06:00:00        # walltime limit

# Step 3A: get the containers with bwa, samtools, python and kma

echo "hostname=$(hostname)"
echo "SLURM_JOB_ID=${SLURM_JOB_ID}"
echo "SLURM_CPUS_PER_TASK=${SLURM_CPUS_PER_TASK}"

# Write jobscript to output file (good for reproducibility)
cat $0

module load ${apptainer_module}
export APPTAINER_TMPDIR="${containerdir}/tmp"
mkdir -p "${APPTAINER_TMPDIR}"

# get_container  <file to create>  <image to download>  <name Nextflow gives this image>
get_container() {
    sif="$1"; image="$2"; nextflow_name="$3"

    if [[ -s "$sif" ]]; then
        echo "Found $sif"
        return 0
    fi
    # Is there a copy in the shared resources folder, or one that the Nextflow pipeline downloaded?
    for copy in "${resources_dir}/containers/$(basename "$sif")" \
                "${repodir}"/work/{apptainer,singularity}/"${nextflow_name}"; do
        if [[ -s "$copy" ]]; then
            echo "Linking $sif to $copy"
            ln -sfn "$copy" "$sif"
            return 0
        fi
    done
    # No: download it. The final name only appears when the download is complete.
    echo "Downloading $image"
    apptainer pull --force "${sif}.tmp${SLURM_JOB_ID}" "$image" && mv "${sif}.tmp${SLURM_JOB_ID}" "$sif"
}

get_container "${amr_sif}" "${amr_image}" "enriquedoster-amrplusplus-4.0.0.img" || exit 1
if [[ "${aligners}" == *kma* ]]; then
    get_container "${kma_sif}" "${kma_image}" "quay.io-biocontainers-kma-1.7.2--h118bc1c_0.img" || exit 1
fi

# Check that they work, and record the versions in the log
source "${scriptdir}/containers.sh"
amr samtools --version | head -n 1
amr python3 -c 'import pysam; print("pysam", pysam.__version__)' || exit 1
if [[ "${aligners}" == *kma* ]]; then
    kma_run kma -v || exit 1
fi
