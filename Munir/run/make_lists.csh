#!/bin/tcsh
# run/make_lists.csh — the file lists of one pass (called by stage 1):
#   data       : runs in [ISO_RUNMIN, ISO_RUNMAX] with files in ISO_DATA, minus ISO_EXCLUDED (or the runs of ISO_RUNLIST)
#                -> <O>/lists/runs.txt, <O>/lists/data/<run>.list (part-*.root, sorted), <O>/lists/data_queue.txt
#   simulation : <sample>/CURRENT/part-*.root of every ISO_SIM_SAMPLES, sorted, ISO_SIM_CHUNK files per list
#                -> <O>/lists/sim/<sample>_NNNN.list, <O>/lists/sim_queue.txt
# Usage: tcsh run/make_lists.csh <frozen config>
set cfg = $1
source $cfg
cd $ISO_TOP
set O = output/$ISO_TAG
set L = $O/lists
mkdir -p $L/data $L/sim
\rm -f $L/runs.txt $L/data_queue.txt $L/sim_queue.txt
set candidates = ( )
if ( "$ISO_RUNLIST" != "" ) then
  set candidates = ( `grep -v '^#' $ISO_RUNLIST` )
else
  set candidates = ( `\ls $ISO_DATA | grep '^[0-9]*$'` )
endif
set nEmpty = 0
set nExcl = 0
foreach run ( $candidates )
  if ( $run < $ISO_RUNMIN || $run > $ISO_RUNMAX ) continue
  set skip = 0
  foreach x ( $ISO_EXCLUDED )
    if ( "$run" == "$x" ) set skip = 1
  end
  if ( $skip ) then
    @ nExcl++
    continue
  endif
  find $ISO_DATA/$run/ -maxdepth 1 -name "*.root" | sort > $L/data/$run.list
  if ( -z $L/data/$run.list ) then
    \rm -f $L/data/$run.list
    @ nEmpty++
    continue
  endif
  echo $run >> $L/runs.txt
  echo $L/data/$run.list >> $L/data_queue.txt
end
touch $L/runs.txt $L/data_queue.txt
echo "data: `wc -l < $L/runs.txt` runs (excluded $nExcl, without files $nEmpty)"
foreach s ( $ISO_SIM_SAMPLES )
  find -L $ISO_SIM/$s/CURRENT/ -maxdepth 1 -name "part-*.root" | sort > $L/sim/all_$s.txt
  split -l $ISO_SIM_CHUNK -d -a 4 $L/sim/all_$s.txt $L/sim/${s}_
  foreach f ( $L/sim/${s}_???? )
    mv $f $f.list
    echo $f.list >> $L/sim_queue.txt
  end
  echo "simulation ${s}: `wc -l < $L/sim/all_$s.txt` files"
end
touch $L/sim_queue.txt
echo "simulation: `wc -l < $L/sim_queue.txt` lists of up to $ISO_SIM_CHUNK files"
