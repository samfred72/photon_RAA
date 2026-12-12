#!/bin/tcsh
# run/stage1_data.csh — stage 1 of 3 of a pass.
#   1. freezes the configuration in output/<tag>/config.csh (later stages and all jobs read this copy)
#   2. checks that every macro of the chain parses and that the calibration inputs exist
#   3. makes the file lists (run/make_lists.csh)
#   4. submits the data jobs (step 1, step 3, step 4, centrality-weight input) and the centrality-weight input of the
#      simulation; each submission is checked to stay under ISO_MAXJOBS
# Stops if output/<tag> exists: a pass is never overwritten.
# Usage (from the repository): tcsh run/stage1_data.csh [config, default config/analysis.csh]
# Next: when condor_q is empty, tcsh run/stage2_sim.csh <tag>
set nonomatch
set cfg = config/analysis.csh
if ( $#argv > 0 ) set cfg = $1
source $cfg
source $ISO_SETUP -n new >& /dev/null
cd $ISO_TOP
set O = output/$ISO_TAG
if ( -e $O ) then
  echo "$O exists: stop (choose a new ISO_TAG)"
  exit 1
endif
mkdir -p $O/summary
set out = $O/summary/stage1.txt
cp $cfg $O/config.csh
set F = $O/config.csh
echo "stage1_data.csh `date`, configuration frozen in $F" | tee $out
set gc = "not a git checkout"
if ( -d $ISO_TOP/.git ) set gc = `git -C $ISO_TOP rev-parse --short HEAD`
echo "repository commit: $gc" >> $out

# ---- macros parse, inputs exist
set bad = 0
foreach m ( data/step1_raw_counts data/step3_fill data/step4_fill calib/cw_fill calib/cw_derive sim/step7_fill \
            data/scheme_inputs analysis/step6_purity analysis/step7_unfold analysis/step8_raa analysis/wp_extract plots/plot_raa )
  set b = `basename $m`
  root -l -b -q -e '.L '$m'.C' >& $O/summary/parse_$b.log
  if ( `grep -ci "error" $O/summary/parse_$b.log` > 0 ) then
    echo "PARSE ERROR in $m.C (see $O/summary/parse_$b.log)" | tee -a $out
    set bad = 1
  endif
end
foreach f ( $ISO_MASK $ISO_BAND )
  if ( ! -e $f ) then
    echo "missing ${f}" | tee -a $out
    set bad = 1
  endif
end
if ( "$ISO_CW" != "derive" && ! -e "$ISO_CW" ) then
  echo "missing centrality weights $ISO_CW" | tee -a $out
  set bad = 1
endif
if ( $bad ) then
  echo "stop: nothing submitted ($O can be removed)" | tee -a $out
  exit 1
endif
echo "macros parse, inputs present" >> $out

# ---- lists and jobs
tcsh run/make_lists.csh $F |& tee -a $out
set L = $O/lists
foreach k ( step1 step3 step4 cw_data )
  tcsh run/submit.csh $F $k $L/data_queue.txt $O/$k |& tee -a $out
end
tcsh run/submit.csh $F cw_sim $L/sim_queue.txt $O/cw_sim |& tee -a $out
echo "When condor_q is empty: tcsh run/stage2_sim.csh $ISO_TAG" | tee -a $out
