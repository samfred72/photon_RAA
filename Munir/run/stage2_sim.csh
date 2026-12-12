#!/bin/tcsh
# run/stage2_sim.csh — stage 2 of 3 of a pass.
#   1. checks that every stage 1 job wrote its file (stops before merging if not)
#   2. merges step 3 and the centrality-weight inputs; derives the centrality weights (ISO_CW = derive) or takes the
#      given file, and records it as ISO_CW_FILE in the frozen configuration
#   3. step 3 summary and the step 8 inputs of both schemes (vertex fractions, trigger efficiencies)
#   4. submits step 7 on the simulation
# Usage (from the repository): tcsh run/stage2_sim.csh <tag>
# Next: when condor_q is empty, tcsh run/stage3_chain.csh <tag>
set nonomatch
if ( $#argv < 1 ) then
  echo "Usage: tcsh run/stage2_sim.csh <tag>"
  exit 1
endif
set F = output/$1/config.csh
if ( ! -e $F ) then
  echo "no ${F}: run stage 1 first"
  exit 1
endif
source $F
source $ISO_SETUP -n new >& /dev/null
cd $ISO_TOP
set O = output/$ISO_TAG
set L = $O/lists
set out = $O/summary/stage2.txt
echo "stage2_sim.csh `date`" > $out
if ( -e $O/merged/step3.root || $?ISO_CW_FILE ) then
  echo "stage 2 already ran for ${ISO_TAG}: stop" | tee -a $out
  exit 1
endif

# ---- 1. completeness
set nRuns = `wc -l < $L/data_queue.txt`
set nSim = `wc -l < $L/sim_queue.txt`
set ok = 1
foreach k ( step1 step3 step4 cw_data cw_sim )
  set n = `find $O/$k -name "*.root" | wc -l`
  set want = $nRuns
  if ( $k == cw_sim ) set want = $nSim
  set nErr = `grep -il "error" $O/$k/*.log | wc -l`
  echo "  ${k}: $n of $want files, $nErr logs with an error" | tee -a $out
  if ( $n != $want ) set ok = 0
end
if ( ! $ok ) then
  echo "MISSING FILES: stop before merging (compare $L/data_queue.txt and $L/sim_queue.txt with the output folders)" | tee -a $out
  exit 1
endif

# ---- 2. merge, centrality weights
mkdir -p $O/merged $O/calib
hadd $O/merged/step3.root $O/step3/*.root >& $O/merged/hadd_step3.log
hadd $O/merged/cw_data.root $O/cw_data/*.root >& $O/merged/hadd_cw_data.log
hadd $O/merged/cw_sim.root $O/cw_sim/*.root >& $O/merged/hadd_cw_sim.log
if ( "$ISO_CW" == "derive" ) then
  root -l -b -q 'calib/cw_derive.C("'$O'/merged/cw_data.root","'$O'/merged/cw_sim.root","'$O'/calib/cw")' |& grep -v '^Processing' > $O/calib/cw_derive.log
  set cwf = $O/calib/cw.txt
else
  set cwf = $ISO_CW
endif
if ( ! -e $cwf ) then
  echo "no centrality weights ${cwf}: stop" | tee -a $out
  exit 1
endif
echo 'setenv ISO_CW_FILE '$cwf'   # added by stage 2' >> $F
echo "" >> $out
echo "=== centrality weights: $cwf" >> $out
grep -v '^#' $cwf >> $out

# ---- 3. step 3 and the step 8 inputs
echo "" >> $out
echo "=== step 3" >> $out
root -l -b -q 'data/step3_summary.C("'$O'/merged/step3.root")' |& grep -v '^Processing' >> $out
foreach s ( A B )
  root -l -b -q 'data/scheme_inputs.C("'$O'/merged/step3.root","'$O'/step4","'$s'")' |& grep -v '^Processing' > $O/summary/inputs_$s.txt
  if ( `grep -c 'for step8_raa' $O/summary/inputs_$s.txt` != 1 ) then
    echo "no step 8 inputs for scheme ${s} (see $O/summary/inputs_$s.txt): stop" | tee -a $out
    exit 1
  endif
  echo "=== step 8 inputs, scheme $s" >> $out
  cat $O/summary/inputs_$s.txt >> $out
end

# ---- 4. simulation jobs
tcsh run/submit.csh $F step7 $L/sim_queue.txt $O/step7 |& tee -a $out
echo "When condor_q is empty: tcsh run/stage3_chain.csh $ISO_TAG" | tee -a $out
