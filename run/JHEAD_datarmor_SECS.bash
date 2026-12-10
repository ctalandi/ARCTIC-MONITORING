#!/bin/bash 
XXDEPENDENCYXX
#SBATCH --partition=cpu
#SBATCH --mem=40g
#SBATCH --time=00:XXTIMEXX:00
#SBATCH --job-name=XXSPTYPEXX_XXCASEXX_XXSYEAXX_XXEYEAXX
#SBATCH --error=XXINITDIRXX/XXPTYPEXX/JOBS-OUT/job_out_XXCASEXX_XXSYEAXX_XXEYEAXX.e
#SBATCH --output=XXINITDIRXX/XXPTYPEXX/JOBS-OUT/job_out_XXCASEXX_XXSYEAXX_XXEYEAXX.o

cd $SLURM_SUBMIT_DIR

export MODULEPATH="$MODULEPATH:/home/ctalandi/modules:.:"

source /usr/share/Modules/init/bash

module load conda
which conda 
conda activate My-JupDask-2026-10
