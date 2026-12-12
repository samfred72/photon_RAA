#!/bin/tcsh
# run/pp_reference.csh — the p+p reference cross section in the Au+Au bins (ISO_PP_TAG of the configuration).
#   submit : lists of the p+p data runs (every run folder of ISO_PP_DATA; pp_step1_counts.C keeps 47289-54000) and of the
#            p+p photon-jet simulation (run28_photonjet* parts, ISO_PP_CHUNK per list); submits pp1 and pp2 jobs
#   finish : merges and computes the p+p cross section (pp_step3_cross_section.C), directly in the Au+Au bins
#            -> output/<ISO_PP_TAG>/xsec_pp.root, the file ISO_PP_REF points to
# Usage (from the repository): tcsh run/pp_reference.csh submit [config]     then     tcsh run/pp_reference.csh finish [config]
set nonomatch
if ( $#argv < 1 ) then
  echo "Usage: tcsh run/pp_reference.csh submit|finish [config]"
  exit 1
endif
set what = $1
set cfg = config/analysis.csh
if ( $#argv > 1 ) set cfg = $2
source $cfg
source $ISO_SETUP -n new >& /dev/null
cd $ISO_TOP
set P = output/$ISO_PP_TAG
if ( $what == submit ) then
  if ( -e $P ) then
    echo "$P exists: stop"
    exit 1
  endif
  mkdir -p $P/lists/data $P/lists/sim $P/summary
  # a pass of its own: the frozen configuration carries the p+p tag as ISO_TAG, so run/submit.csh writes under $P
  cp $cfg $P/config.csh
  echo "setenv ISO_TAG $ISO_PP_TAG   # p+p pass" >> $P/config.csh
  \rm -f $P/lists/data_queue.txt $P/lists/sim_queue.txt
  foreach run ( `\ls $ISO_PP_DATA | grep '^[0-9]*$'` )
    \ls $ISO_PP_DATA/$run/part-*.root > $P/lists/data/$run.list
    if ( -z $P/lists/data/$run.list ) then
      \rm -f $P/lists/data/$run.list
      continue
    endif
    echo $P/lists/data/$run.list >> $P/lists/data_queue.txt
  end
  find $ISO_PP_SIM -path "*run28_photonjet*" -name "part-*.root" | sort > $P/lists/sim_all.txt
  split -l $ISO_PP_CHUNK -d -a 4 $P/lists/sim_all.txt $P/lists/sim/chunk_
  foreach f ( $P/lists/sim/chunk_???? )
    mv $f $f.list
    echo $f.list >> $P/lists/sim_queue.txt
  end
  echo "p+p: `wc -l < $P/lists/data_queue.txt` data runs, `wc -l < $P/lists/sim_queue.txt` simulation lists" | tee $P/summary/submit.txt
  tcsh run/submit.csh $P/config.csh pp1 $P/lists/data_queue.txt $P/pp1 |& tee -a $P/summary/submit.txt
  tcsh run/submit.csh $P/config.csh pp2 $P/lists/sim_queue.txt $P/pp2 |& tee -a $P/summary/submit.txt
  echo "When condor_q is empty: tcsh run/pp_reference.csh finish $cfg"
else if ( $what == finish ) then
  mkdir -p $P/summary
  set out = $P/summary/finish.txt
  echo "pp_reference.csh finish `date`" > $out
  set n1 = `find $P/pp1 -name "*.root" | wc -l`
  set n2 = `find $P/pp2 -name "*.root" | wc -l`
  echo "data $n1 of `wc -l < $P/lists/data_queue.txt`, simulation $n2 of `wc -l < $P/lists/sim_queue.txt`" | tee -a $out
  if ( $n1 != `wc -l < $P/lists/data_queue.txt` || $n2 != `wc -l < $P/lists/sim_queue.txt` ) then
    echo "MISSING FILES: stop" | tee -a $out
    exit 1
  endif
  if ( -e $P/xsec_pp.root ) then
    echo "$P/xsec_pp.root exists: stop" | tee -a $out
    exit 1
  endif
  hadd $P/pp_step1.root $P/pp1/*.root >& $P/hadd_pp1.log
  hadd $P/pp_step2.root $P/pp2/*.root >& $P/hadd_pp2.log
  root -l -b -q 'pp/pp_step3_cross_section.C("'$P'/pp_step1.root","'$P'/pp_step2.root","'$P'/xsec_pp.root","",'$ISO_PURITY_SMOOTH')' >& $P/xsec_pp.log
  grep -h "ERROR" $P/xsec_pp.log | tee -a $out
  grep -h "unfolded (" $P/xsec_pp.log | tee -a $out
  echo "p+p reference: $P/xsec_pp.root (ISO_PP_REF)" | tee -a $out
else
  echo "Usage: tcsh run/pp_reference.csh submit|finish [config]"
  exit 1
endif
