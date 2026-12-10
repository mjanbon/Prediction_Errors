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
# The MATLAB entry point checks the actual dimensions and exits safely if
# the uploaded file has fewer tasks.

module load matlab

CODE_DIR="/data/SBBS-PIDProject/Maxime/Prediction_Errors/CoI-pipeline/Code/Jittering_Code"
N_PERM=0

matlab -nodisplay -nosplash -r "addpath('${CODE_DIR}'); main_CoCI_jitterERP_task(${SLURM_ARRAY_TASK_ID},2,${N_PERM}); quit"
