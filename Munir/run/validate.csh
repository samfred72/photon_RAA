#!/bin/tcsh
# run/validate.csh — proves that this repository gives the same numbers as the development area, without Condor.
#   fill macros   : step 1, step 3, step 4 and the centrality-weight input on a few runs, step 7 and the centrality-weight
#                   input on one simulation list, run here and compared file by file with the development outputs of
#                   the same run or list
#   analysis      : step 6, unfolding and step 8 (both schemes) run here on the development area's merged step 1, step 3
#                   and step 7 files; step 6's per-bin purity, leakages and correction compared with the development area
#                   (the yield method changed: likelihood fit, no Pade smoothing, so the yields themselves differ by design)
# Every comparison is tools/compare_outputs.C (identical within the relative tolerance, default 1e-9).
# Arguments: <development area>  <its tag, e.g. v4all>  [number of runs, default 2]  [tolerance]
#   development area layout (isoPhotonAuAu): output/step1_<tag>/step1/step1_<run>.root, output/step3_<tag>/step3/,
#   output/step4_<tag>/step4/, output/cw_<tag>/cw/, output/step7_<tag>/step7/, output/chain_<tag>/, lists/
# Output: output/validate_<tag>/ and output/validate_<tag>/validate.txt (one line per comparison, a verdict at the end)
# Usage (from the repository): tcsh run/validate.csh /gpfs/mnt/gpfs02/sphenix/user/mdaradkeh1/isoPhotonAuAu v4all 2
set nonomatch
if ( $#argv < 2 ) then
  echo "Usage: tcsh run/validate.csh <development area> <tag> [number of runs] [tolerance]"
  exit 1
endif
set DEV = $1
set T = $2
set nRun = 2
if ( $#argv > 2 ) set nRun = $3
set tol = 1e-9
if ( $#argv > 3 ) set tol = $4
source config/analysis.csh
source $ISO_SETUP -n new >& /dev/null
cd $ISO_TOP
set V = output/validate_$T
if ( -e $V ) then
  echo "$V exists: stop"
  exit 1
endif
mkdir -p $V/lists
set out = $V/validate.txt
echo "validate.csh `date`: this repository against $DEV (tag $T), tolerance $tol" > $out
# the configuration of the development pass: its mask, band and weights
cp config/analysis.csh $V/config.csh
echo "setenv ISO_TAG validate_$T" >> $V/config.csh
echo "setenv ISO_CW_FILE $DEV/plots/cw_$T/cw.txt" >> $V/config.csh
echo "setenv ISO_MASK $DEV/plots/mask_v4/tower_mask_auau_v4.txt" >> $V/config.csh
echo "setenv ISO_BAND $DEV/plots/mbdcalo_v4/mbdcalo_band.yaml" >> $V/config.csh
set F = $V/config.csh
set nBad = 0
set nCmp = 0

# ---- fill macros: data runs from the middle of the development run list, one simulation list
set runs = ( `awk 'NR % 400 == 200' $DEV/lists/runs_auau_$T.txt | head -$nRun` )
set sim = `head -1 $DEV/lists/sim_${T}_chunks.txt`
echo "runs: $runs; simulation list: $sim" | tee -a $out
foreach run ( $runs )
  cp $DEV/lists/runs_v4/$run.list $V/lists/$run.list
  foreach k ( step1 step3 step4 cw_data )
    tcsh run/job.csh $F $k $V/lists/$run.list $V/$k
  end
  foreach pair ( "step1 $DEV/output/step1_$T/step1/step1_$run.root" "step3 $DEV/output/step3_$T/step3/step3_$run.root" \
                 "step4 $DEV/output/step4_$T/step4/step4_$run.root" "cw_data $DEV/output/cw_$T/cw/$run.root" )
    set p = ( $pair )
    root -l -b -q 'tools/compare_outputs.C("'$V'/'$p[1]'/'$run'.root","'$p[2]'",'$tol')' >& $V/cmp_$p[1]_$run.txt
    set r = "`tail -1 $V/cmp_$p[1]_$run.txt`"
    echo "  $p[1] run ${run}: $r" | tee -a $out
    @ nCmp++
    if ( "$r" != "RESULT: IDENTICAL" ) @ nBad++
  end
end
set sname = `basename $sim .list`
cp $DEV/$sim $V/lists/$sname.list
tcsh run/job.csh $F step7 $V/lists/$sname.list $V/step7
tcsh run/job.csh $F cw_sim $V/lists/$sname.list $V/cw_sim
foreach pair ( "step7 $DEV/output/step7_$T/step7/$sname.root" "cw_sim $DEV/output/cw_$T/cw/$sname.root" )
  set p = ( $pair )
  root -l -b -q 'tools/compare_outputs.C("'$V'/'$p[1]'/'$sname'.root","'$p[2]'",'$tol')' >& $V/cmp_$p[1]_sim.txt
  set r = "`tail -1 $V/cmp_$p[1]_sim.txt`"
  echo "  $p[1] ${sname}: $r" | tee -a $out
  @ nCmp++
  if ( "$r" != "RESULT: IDENTICAL" ) @ nBad++
end

# ---- analysis macros on the development area's merged files (nominal)
set DC = $DEV/output/chain_$T
set A = $V/chain
mkdir -p $A
set vfA = `grep 'for step8_xsec' $DEV/output/chain_inputs_$T/inputs_A.txt | awk -F'"' '{print $2}'`
set epA = `grep 'for step8_xsec' $DEV/output/chain_inputs_$T/inputs_A.txt | awk -F'"' '{print $4}'`
set vfB = `grep 'for step8_xsec' $DEV/output/chain_inputs_$T/inputs_B.txt | awk -F'"' '{print $2}'`
set epB = `grep 'for step8_xsec' $DEV/output/chain_inputs_$T/inputs_B.txt | awk -F'"' '{print $4}'`
set s3 = $DEV/output/step3_$T/step3_merged.root
set pp = $DEV/output/pp_v3_iso10/xsec_pp_in_oddbins.root
root -l -b -q 'analysis/step6_purity.C("'$DC'/step1_merged.root","'$DC'/step7_merged.root","'$A'/step6.root")' >& $A/step6.log
root -l -b -q 'analysis/step7_unfold.C("'$DC'/step7_merged.root","'$A'/step6.root","'$A'/unfold.root")' >& $A/unfold.log
# development step 8 of the nominal with this p+p reference: scheme A with the default <T_AA> (NOM/pp10), scheme B with
# Sam's <T_AA> (NOMS/pp10)
root -l -b -q 'analysis/step8_raa.C("'$s3'","'$A'/step6.root","'$A'/unfold.root","'$pp'","'$vfA'","'$epA'","'$A'/step8_A.root","","A")' >& $A/step8_A.log
root -l -b -q 'analysis/step8_raa.C("'$s3'","'$A'/step6.root","'$A'/unfold.root","'$pp'","'$vfB'","'$epB'","'$A'/step8_B.root","","B","'$ISO_TAA_B'","'$ISO_DTAA_B'")' >& $A/step8_B.log
# step 6: the per-bin purity S / A of the likelihood fit must equal the per-bin ABCD solution of the development area
# (h_purity_<class>), and the leakages, raw purity and correction are unchanged. The smoothing, the errors, the unfolding
# and step 8 follow from the new yield method and are not compared (their numbers are printed in $A/*.log).
set D6 = $DC/NOM/step6.root
foreach pair ( "h_purity_0,h_purity_1,h_purity_2,h_purity_3,h_purity_4,h_purity_5,h_purity_6 1e-4 purity_per_bin" \
               "h_leak_,h_purity_raw_,h_correction_ 1e-9 leakage_raw_correction" )
  set p = ( $pair )
  root -l -b -q 'tools/compare_outputs.C("'$A'/step6.root","'$D6'",'$p[2]',0,"'$p[1]'",1)' >& $V/cmp_step6_$p[3].txt
  set r = "`tail -1 $V/cmp_step6_$p[3].txt`"
  echo "  step 6 ${p[3]}: $r" | tee -a $out
  @ nCmp++
  if ( "$r" != "RESULT: IDENTICAL" ) @ nBad++
end
echo "  unfolding and step 8: new yield method, not compared (R_AA in $A/step8_A.log, $A/step8_B.log)" | tee -a $out
if ( $nBad == 0 ) then
  echo "VALIDATION PASSED: $nCmp of $nCmp comparisons identical" | tee -a $out
else
  echo "VALIDATION FAILED: $nBad of $nCmp comparisons differ (details in $V/cmp_*.txt)" | tee -a $out
endif
