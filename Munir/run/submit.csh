#!/bin/tcsh
# run/submit.csh — writes and submits one Condor submission: run/job.csh <kind> on every list of a queue file.
# Usage: tcsh run/submit.csh <frozen config> <kind> <queue file: one list path per line> <output folder>
# Stops (submits nothing) if the queue file is empty or holds more than ISO_MAXJOBS lists.
if ( $#argv < 4 ) then
  echo "Usage: tcsh run/submit.csh <frozen config> <kind> <queue file> <output folder>"
  exit 1
endif
set cfg = $1
set kind = $2
set queue = $3
set odir = $4
source $cfg
cd $ISO_TOP
set O = output/$ISO_TAG
set n = `cat $queue | wc -l`
if ( $n == 0 || $n > $ISO_MAXJOBS ) then
  echo "submit ${kind}: $n jobs in $queue (allowed 1-$ISO_MAXJOBS): NOT submitted"
  exit 1
endif
mkdir -p $O/jobs $O/condor $odir
set job = $O/jobs/$kind.job
echo "Universe       = vanilla" > $job
echo "Executable     = /bin/tcsh" >> $job
echo 'Arguments      = run/job.csh '"$cfg $kind"' $(list) '"$odir" >> $job
echo "Initialdir     = $ISO_TOP" >> $job
echo "Output         = $O/condor/${kind}_"'$(Process).out' >> $job
echo "Error          = $O/condor/${kind}_"'$(Process).err' >> $job
echo "Log            = /tmp/${USER}_iso_${ISO_TAG}_$kind.log" >> $job
echo "request_memory = 2GB" >> $job
echo "Queue list from $queue" >> $job
echo "submit ${kind}: $n jobs -> $odir   (`condor_submit $job | tail -1`)"
