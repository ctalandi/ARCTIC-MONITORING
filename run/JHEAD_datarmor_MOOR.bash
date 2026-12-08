#!/bin/bash 
XXDEPENDENCYXX
#SBATCH --partition=cpu
#SBATCH --mem=8g
#SBATCH --time=00:XXTIMEXX:00
#SBATCH --job-name=XXSPTYPEXX_XXCASEXX_XXSYEAXX_XXEYEAXX
#SBATCH --error=XXINITDIRXX/XXPTYPEXX/JOBS-OUT/job_out_XXCASEXX_XXSYEAXX_XXEYEAXX.e
#SBATCH --output=XXINITDIRXX/XXPTYPEXX/JOBS-OUT/job_out_XXCASEXX_XXSYEAXX_XXEYEAXX.o

cd $SLURM_SUBMIT_DIR

export MODULEPATH="$MODULEPATH:/home/ctalandi/modules:.:"

source /usr/share/Modules/init/bash
module load conda

#source /appli/anaconda/versions/miniforge3-24.11.3-0/etc/profile.d/conda.sh
which conda 
conda activate My-JupDask-2026-10
