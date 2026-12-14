#!/bin/bash
#
# Generate synoptic atmospheric forcing with atmo_synoptic.sh, unless the forcing
# already in force/synoptic/$E was made with the same forcing option and covers
# start..end. atmo_synoptic.sh overwrites existing forcing, so this avoids
# regenerating it on every job, e.g. when a run is split into several segments.
#
# Must be run in the expt dir, like atmo_synoptic.sh.
#
if [ $# -ne 3 ] ; then
   echo " $(basename $0) needs synoptic forcing option, start time and end time"
   echo ""
   echo "Example:"
   echo "    $(basename $0) era5+lw 2013-01-01T00:00:00  2013-01-05T00:00:00 "
   echo "Generates forcing from era5+lw over the time span, unless it is already there"
   exit 1
fi
forcing=$1
start=$2
stop=$3

if [ ! -f EXPT.src ] ; then
   echo "Could not find EXPT.src. This script must be run in expt dir"
   exit 1
fi
BASEDIR=$(cd .. && pwd)
MYDIR=$(cd $(dirname $0) && pwd)   # not BINDIR: REGION.src sets that
source ${BASEDIR}/REGION.src || { echo "Could not source ${BASEDIR}/REGION.src" ; exit 1 ; }
source ./EXPT.src            || { echo "Could not source ./EXPT.src" ; exit 1 ; }
FORCDIR=$BASEDIR/force/synoptic/$E

# Times in the .b files are in HYCOM days (days since 1900-12-31)
epoch() { date -u -d "${1/T/ } UTC" +%s ; }
hycom_day() { awk -v t="$(epoch "$1")" -v t0="$(epoch 1900-12-31T00:00:00)" 'BEGIN { printf "%.10f\n", (t-t0)/86400 }' ; }

# 0 if forcing file $1 was made with option $forcing and covers HYCOM days $2..$3
forcing_covers() {
   local b=$1 first last
   [ -s $b -a -s ${b%.b}.a ] || return 1
   [ "$(head -n 1 $b | awk '{print $1}')" == "$forcing" ] || return 1
   first=$(head -n 6 $b | tail -n 1 | sed "s/.*=//" | awk '{print $1}')
   last=$(tail -n 1 $b | sed "s/.*=//" | awk '{print $1}')
   awk -v f=$first -v l=$last -v s=$2 -v e=$3 'BEGIN { exit !(f <= s && l >= e) }'
}

fs=$(hycom_day $start) ; fe=$(hycom_day $stop) ; ok=1
for v in radflx shwflx vapmix airtmp precip mslprs wndewd wndnwd dewpt ; do
   forcing_covers $FORCDIR/$v.b $fs $fe || { ok=0 ; break ; }
done
if [ $ok -eq 1 ] ; then
   echo "Atmospheric forcing ($forcing) in $FORCDIR already covers $start..$stop"
   exit 0
fi
echo "Generating atmospheric forcing ($forcing) for $start..$stop in $FORCDIR"
${MYDIR}/atmo_synoptic.sh $forcing $start $stop
