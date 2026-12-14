#!/bin/bash -l

#SBATCH --account=nn9481k
#SBATCH --job-name=TP2_01.0
#SBATCH --time="48:00:00"
#SBATCH --nodes=4 # number of nodes
#SBATCH --ntasks=504 # number of cores

#SBATCH -o log/HY_CICE.%J.out
#SBATCH -e log/HY_CICE.%J.err

#
# Cycled spin-up: runs CYCLE_START..CYCLE_END NCYCLES times with GLORYS boundaries,
# see bin/cycle_spinup.sh and docs/running.md (Cycled spin-up).
#
export NMPI=504
export SLURM_SUBMIT_DIR=$(pwd)
# Enter directory from where the job was submitted
cd $SLURM_SUBMIT_DIR       ||  { echo "Could not go to dir $SLURM_SUBMIT_DIR  "; exit 1; }

# Initialize environment (sets Scratch dir ($S), Data dir $D ++ )
source ../REGION.src  || { echo "Could not source ../REGION.src "; exit 1; }
source ./EXPT.src  || { echo "Could not source EXPT.src"; exit 1; }
source $NHCROOT/environment/betzy_env.sh || { echo "Could not source betzy_env.sh "; exit 1; }
module load Miniforge3/24.1.2-0          || { echo "Could not load Miniforge3 module"; exit 1; }
source ${EBROOTMINIFORGE3}/bin/activate  || { echo "Could not activate Miniforge3 base"; exit 1; }
conda activate hycom-cice                || { echo "Could not activate hycom-cice conda environment"; exit 1; }
echo "NMPI =$NMPI (Number of MPI tasks needed for running job) "

# ------------------- Cycle settings ---------------------------------
export SPINUP_START="1993-09-01T00:00:00"   # start of cycle 1
export CYCLE_START="1993-01-01T00:00:00"    # start of cycles 2..NCYCLES
export CYCLE_END="1998-01-01T00:00:00"      # end of every cycle (wrap date)
export NCYCLES=5
export CYCLES_PER_JOB=1                     # cycles per job; one cycle must fit in the wall-time limit
export JOBSCRIPT=srjob_cycle.sh             # this script, for resubmission
export ATMO_FORCING="era5+lw"               # forcing option for atmo_synoptic.sh; "" to never generate forcing
export HINDCAST_WRAP=1                      # 1: after the last cycle, wrap its restarts to CYCLE_START in data/ for the hindcast; 0: no wrap
# --------------------------------------------------------------------

../bin/cycle_spinup.sh
