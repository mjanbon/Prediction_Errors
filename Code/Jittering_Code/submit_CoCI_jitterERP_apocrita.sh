#!/bin/bash
#SBATCH -o /data/SBBS-PIDProject/Maxime/Logs/Jitter/CoCI_jitterERP_%A_%a.log
#SBATCH --mem-per-cpu=32G
#SBATCH -t 239:00:00
#SBATCH -n 1
#SBATCH --array=1-1575
#SBATCH --partition=compute

# Submit from Apocrita with:
#   sbatch submit_CoCI_jitterERP_apocrita.sh
#
# Current array size: 7 jitterERP entries x 15 electrodes x 15 electrodes.
# The task entry point deliberately analyses only E1-E15, even if the data
# file contains additional channels.

module load matlab

CODE_DIR="${SLURM_SUBMIT_DIR}/Code/Jittering_Code"
if [ ! -f "${CODE_DIR}/main_CoCI_jitterERP_task.m" ]; then
    if [ -f "${SLURM_SUBMIT_DIR}/main_CoCI_jitterERP_task.m" ]; then
        CODE_DIR="${SLURM_SUBMIT_DIR}"
    else
        echo "ERROR: MATLAB code not found in ${SLURM_SUBMIT_DIR}/Code/Jittering_Code or ${SLURM_SUBMIT_DIR}" >&2
        exit 2
    fi
fi

N_PERM=100
export MCR_CACHE_ROOT="/tmp/matlab_${SLURM_JOB_ID}_${SLURM_ARRAY_TASK_ID}"
mkdir -p "${MCR_CACHE_ROOT}"

matlab -singleCompThread -batch "addpath('${CODE_DIR}'); main_CoCI_jitterERP_task(${SLURM_ARRAY_TASK_ID},2,${N_PERM});"
