#!/bin/bash
#
# Cycled spin-up: run the period CYCLE_START..CYCLE_END NCYCLES times with the same
# (GLORYS) boundary and atmospheric forcing. Called from the job script srjob_cycle.sh
# in the expt dir, which sets the variables below. blkdat.input must have the GLORYS
# nesting settings. At the end of each cycle the restart files valid at CYCLE_END are
# wrapped to CYCLE_START (cycle_wrap.py) and the next cycle starts from them.
#
# Cycle NN writes to its own data directory data/cycle_NN (D in EXPT.src must contain
# ${SPINUP_CYCLE:+/cycle_${SPINUP_CYCLE}}). The first cycle starts at SPINUP_START, which can lie
# inside the period (e.g. a September start from a GLORYS state). It needs the HYCOM
# restart for SPINUP_START in data/cycle_01; without a CICE restart at SPINUP_START,
# CICE is cold-started from ice_initial.nc (INITFLG="--init-ice").
#
# The job can be resubmitted at any time: it continues from the latest restart pair
# found in the cycle data directories. It runs up to CYCLES_PER_JOB cycles per job (an
# interrupted cycle is continued from its latest restart) and resubmits JOBSCRIPT
# until all cycles are done.
#
# With HINDCAST_WRAP=1, the restarts valid at CYCLE_END of the last cycle are finally
# wrapped to CYCLE_START in the plain data directory data/ (SPINUP_CYCLE unset). The
# hindcast is then started separately with srjob.sh (START=CYCLE_START, INITFLG="").
#
# Variables set by the job script:
#   NMPI             number of MPI tasks
#   SPINUP_START     start of cycle 1, YYYY-mm-ddTHH:MM:SS
#   CYCLE_START      start of cycles 2..NCYCLES
#   CYCLE_END        end of every cycle (wrap date)
#   NCYCLES          number of cycles
#   CYCLES_PER_JOB   cycles per job; one cycle must fit in the wall-time limit
#   JOBSCRIPT        job script to resubmit (relative to the expt dir)
#   ATMO_FORCING     forcing option for atmo_synoptic.sh; "" to never generate forcing
#   HINDCAST_WRAP    1: after the last cycle, wrap its restarts to CYCLE_START in data/
#
for v in NMPI SPINUP_START CYCLE_START CYCLE_END NCYCLES CYCLES_PER_JOB JOBSCRIPT HINDCAST_WRAP ; do
   [ -n "${!v}" ] || { echo "$(basename $0): $v is not set (set it in the job script)"; exit 1; }
done
[ -f EXPT.src ] || { echo "Could not find EXPT.src. This script must be run in expt dir"; exit 1; }
EXPTDIR=$(pwd)
MYDIR=$(cd $(dirname $0) && pwd)   # not BINDIR: REGION.src sets that

# A job submitted with --export=NONE has SLURM_EXPORT_ENV=NONE, which srun would pass on:
# hycom_cice would then start without the loaded modules. Unsetting it makes srun (and
# the resubmitted job) use the current environment, as without --export=NONE.
unset SLURM_EXPORT_ENV

# Seconds since epoch of an ISO date YYYY-mm-ddTHH:MM:SS
epoch() { date -u -d "${1/T/ } UTC" +%s ; }

# ISO date of HYCOM restart suffix YYYY_DDD_HH_SSSS
restart_iso() {
   local y=${1:0:4} d=${1:5:3} h=${1:9:2} s=${1:12:4}
   date -u -d "$y-01-01 00:00:00 UTC +$((10#$d-1)) days +$((10#$h)) hours +$((10#$s)) seconds" +%Y-%m-%dT%H:%M:%S
}

# CICE restart file (relative to data dir) valid at ISO date
cice_restart() {
   local dsec=$(( $(epoch $1) % 86400 ))
   printf "cice/iced.%s-%05d.nc" ${1:0:10} $dsec
}

# Latest date in [first,last] with a HYCOM restart in data dir $1 and a CICE restart
# (or no CICE restart needed: date == $4). Prints nothing if there is none.
latest_restart() {
   local dir=$1 first=$(epoch $2) last=$(epoch $3) coldice=$4 best="" bestsec=0 f iso sec
   for f in $dir/restart.[0-9][0-9][0-9][0-9]_[0-9][0-9][0-9]_[0-9][0-9]_[0-9][0-9][0-9][0-9].b ; do
      [ -f "$f" ] || continue
      [ -f "${f%.b}.a" ] || continue
      iso=$(restart_iso $(basename $f .b | sed "s/^restart\.//"))
      sec=$(epoch $iso)
      [ $sec -ge $first -a $sec -le $last ] || continue
      [ -f $dir/$(cice_restart $iso) -o "$iso" == "$coldice" ] || continue
      if [ $sec -gt $bestsec ] ; then best=$iso ; bestsec=$sec ; fi
   done
   echo $best
}

[ $(epoch $CYCLE_START) -lt $(epoch $CYCLE_END) ] || { echo "CYCLE_START must be before CYCLE_END"; exit 1; }
[ $(epoch $SPINUP_START) -ge $(epoch $CYCLE_START) -a $(epoch $SPINUP_START) -lt $(epoch $CYCLE_END) ] || \
   { echo "SPINUP_START must lie in [CYCLE_START,CYCLE_END)"; exit 1; }

# Atmospheric forcing is the same for all cycles: generate it once for CYCLE_START..CYCLE_END
# (not SPINUP_START..CYCLE_END: cycles 2.. start at CYCLE_START), unless it is already there
if [ -n "$ATMO_FORCING" ] ; then
   $MYDIR/atmo_synoptic_ifneeded.sh $ATMO_FORCING $CYCLE_START $CYCLE_END || { echo "atmo_synoptic.sh failed"; exit 1; }
fi

PREV_D=""
NDONE=0                              # cycles run in this job
for c in $(seq 1 $NCYCLES) ; do
   export SPINUP_CYCLE=$(printf "%02d" $c)
   cd $EXPTDIR || { echo "Could not go to dir $EXPTDIR"; exit 1; }
   source ./EXPT.src  || { echo "Could not source EXPT.src"; exit 1; }
   [[ "$D" == */cycle_${SPINUP_CYCLE} ]] || { echo "D=$D does not end in cycle_${SPINUP_CYCLE}. Add \${SPINUP_CYCLE:+/cycle_\${SPINUP_CYCLE}} to D in EXPT.src"; exit 1; }

   # CICE restart only optional at SPINUP_START of cycle 1 (cold start of CICE)
   if [ $c -eq 1 ] ; then first=$SPINUP_START ; coldice=$SPINUP_START ; else first=$CYCLE_START ; coldice=none ; fi
   cur=$(latest_restart $D $first $CYCLE_END $coldice)
   if [ -z "$cur" ] ; then
      if [ $c -eq 1 ] ; then
         echo "Cycle $SPINUP_CYCLE: no HYCOM restart for $SPINUP_START in $D" ; exit 1
      fi
      echo "Cycle $SPINUP_CYCLE: wrapping restarts $CYCLE_END in $PREV_D to $CYCLE_START in $D"
      python $MYDIR/cycle_wrap.py $PREV_D $D $CYCLE_END $CYCLE_START --blkdat blkdat.input --ice-in ice_in \
         || { echo "cycle_wrap.py failed"; exit 1; }
      cur=$CYCLE_START
   fi
   echo "Cycle $SPINUP_CYCLE: continuing from $cur"

   if [ $(epoch $cur) -lt $(epoch $CYCLE_END) ] ; then
      START=$cur
      END=$CYCLE_END
      INITFLG=""
      if [ $c -eq 1 -a "$START" == "$SPINUP_START" -a ! -f $D/$(cice_restart $START) ] ; then
         INITFLG="--init-ice"
      fi
      echo "Cycle $SPINUP_CYCLE: Start time: $START"
      echo "Cycle $SPINUP_CYCLE: End   time: $END"
      echo "Cycle $SPINUP_CYCLE: INITFLG=$INITFLG"

      # Transfer data files to scratch - must be in "expt_XXX" dir for this script
      cd $EXPTDIR || { echo "Could not go to dir $EXPTDIR"; exit 1; }
      $MYDIR/expt_preprocess.sh $START $END $INITFLG        ||  { echo "Preprocess had fatal errors "; exit 1; }

      # Enter Scratch/run dir and Run model
      cd $S  ||  { echo "Could not go to dir $S  "; exit 1; }
      srun -n $NMPI --cpu_bind=cores ./hycom_cice

      # Cleanup and move data files to data directory - must be in "expt_XXX" dir for this script
      cd $EXPTDIR     ||  { echo "Could not go to dir $EXPTDIR  "; exit 1; }
      $MYDIR/expt_postprocess.sh

      [ "$(latest_restart $D $END $END none)" == "$END" ] || \
         { echo "Cycle $SPINUP_CYCLE: no HYCOM/CICE restart for $END in $D after cycle, stopping"; exit 1; }
      NDONE=$((NDONE+1))
      if [ $c -lt $NCYCLES -a $NDONE -ge $CYCLES_PER_JOB ] ; then
         echo "Cycle $SPINUP_CYCLE finished, resubmitting $JOBSCRIPT"
         cd "$EXPTDIR" && sbatch "$JOBSCRIPT" || { echo "Could not resubmit $JOBSCRIPT"; exit 1; }
         exit 0
      fi
   fi
   echo "Cycle $SPINUP_CYCLE finished"
   PREV_D=$D
done
echo "All $NCYCLES cycles finished"

# Hindcast start: wrap the restarts valid at CYCLE_END of the last cycle to CYCLE_START in
# the hindcast data directory (D without cycle_NN). Skipped if they are already there.
if [ "$HINDCAST_WRAP" == "1" ] ; then
   cd $EXPTDIR || { echo "Could not go to dir $EXPTDIR"; exit 1; }
   unset SPINUP_CYCLE
   source ./EXPT.src  || { echo "Could not source EXPT.src"; exit 1; }
   if [ "$(latest_restart $D $CYCLE_START $CYCLE_START none)" == "$CYCLE_START" ] ; then
      echo "Hindcast: HYCOM/CICE restarts for $CYCLE_START already in $D, not wrapping"
   else
      echo "Hindcast: wrapping restarts $CYCLE_END in $PREV_D to $CYCLE_START in $D"
      python $MYDIR/cycle_wrap.py $PREV_D $D $CYCLE_END $CYCLE_START --blkdat blkdat.input --ice-in ice_in \
         || { echo "cycle_wrap.py failed"; exit 1; }
   fi
   echo "Hindcast: start it with srjob.sh, START=\"$CYCLE_START\", INITFLG=\"\""
fi
exit 0
