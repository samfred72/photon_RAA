#!/bin/tcsh
# run/stage3_chain.csh — stage 3 of 3 of a pass: merges steps 1 and 7, then for the nominal (NOM) and, with
# ISO_VARIANTS = 1, the working-point variants (REF T60 T80 I70 I90): step 6 (purity), step 7 unfolding, step 8 in
# both schemes. Plots of the nominal, and a summary in output/<tag>/summary/chain.txt.
# The optional data-driven ID correction (ISO_IDSF, ISO_LEAKSCALE) is applied when set in the configuration.
# Usage (from the repository): tcsh run/stage3_chain.csh <tag>
set nonomatch
if ( $#argv < 1 ) then
  echo "Usage: tcsh run/stage3_chain.csh <tag>"
  exit 1
endif
set F = output/$1/config.csh
if ( ! -e $F ) then
  echo "no $F"
  exit 1
endif
source $F
source $ISO_SETUP -n new >& /dev/null
cd $ISO_TOP
set O = output/$ISO_TAG
set C = $O/chain
set out = $O/summary/chain.txt
if ( -e $C ) then
  echo "$C exists: stop (nothing overwritten)"
  exit 1
endif
echo "stage3_chain.csh `date`" > $out
set nSim = `wc -l < $O/lists/sim_queue.txt`
set n7 = `find $O/step7 -name "*.root" | wc -l`
echo "step 7: $n7 of $nSim files, `grep -il 'error' $O/step7/*.log | wc -l` logs with an error" | tee -a $out
if ( $n7 != $nSim ) then
  echo "MISSING FILES: stop" | tee -a $out
  exit 1
endif
foreach f ( $ISO_PP_REF $O/merged/step3.root $O/summary/inputs_A.txt $O/summary/inputs_B.txt )
  if ( ! -e $f ) then
    echo "missing ${f}: stop" | tee -a $out
    exit 1
  endif
end
set vfA = `grep 'for step8_raa' $O/summary/inputs_A.txt | awk -F'"' '{print $2}'`
set epA = `grep 'for step8_raa' $O/summary/inputs_A.txt | awk -F'"' '{print $4}'`
set vfB = `grep 'for step8_raa' $O/summary/inputs_B.txt | awk -F'"' '{print $2}'`
set epB = `grep 'for step8_raa' $O/summary/inputs_B.txt | awk -F'"' '{print $4}'`
echo "scheme A: vertex fractions $vfA, trigger efficiencies $epA" >> $out
echo "scheme B: vertex fractions $vfB, trigger efficiencies $epB" >> $out
if ( "$ISO_IDSF" != "" ) then
  setenv STEP8_IDSF "$ISO_IDSF"
  echo "photon-ID scale factor (step 8): $ISO_IDSF" | tee -a $out
endif
if ( "$ISO_LEAKSCALE" != "" ) then
  setenv STEP6_LEAKSCALE "$ISO_LEAKSCALE"
  echo "leakage scale (step 6): $ISO_LEAKSCALE" | tee -a $out
endif

hadd $O/merged/step1.root $O/step1/*.root >& $O/merged/hadd_step1.log
hadd $O/merged/step7.root $O/step7/*.root >& $O/merged/hadd_step7.log
set vars = ( NOM )
if ( $ISO_VARIANTS ) set vars = ( NOM REF T60 T80 I70 I90 )
foreach v ( $vars )
  set D = $C/$v
  mkdir -p $D
  if ( $v == NOM ) then
    set s1 = $O/merged/step1.root
    set s7 = $O/merged/step7.root
  else
    set s1 = $D/step1.root
    set s7 = $D/step7.root
    root -l -b -q 'analysis/wp_extract.C("'$O'/merged/step1.root","'$v'","'$s1'")' >& $D/extract.log
    root -l -b -q 'analysis/wp_extract.C("'$O'/merged/step7.root","'$v'","'$s7'")' >>& $D/extract.log
  endif
  echo "${v}: step 6, unfolding, step 8"
  root -l -b -q 'analysis/step6_purity.C("'$s1'","'$s7'","'$D'/step6.root","",'$ISO_PURITY_SMOOTH')' >& $D/step6.log
  root -l -b -q 'analysis/step7_unfold.C("'$s7'","'$D'/step6.root","'$D'/unfold.root")' >& $D/unfold.log
  root -l -b -q 'analysis/step8_raa.C("'$O'/merged/step3.root","'$D'/step6.root","'$D'/unfold.root","'$ISO_PP_REF'","'$vfA'","'$epA'","'$D'/step8_A.root","","A","'$ISO_TAA_A'","'$ISO_DTAA_A'")' >& $D/step8_A.log
  root -l -b -q 'analysis/step8_raa.C("'$O'/merged/step3.root","'$D'/step6.root","'$D'/unfold.root","'$ISO_PP_REF'","'$vfB'","'$epB'","'$D'/step8_B.root","","B","'$ISO_TAA_B'","'$ISO_DTAA_B'")' >& $D/step8_B.log
  echo "  ${v}: `grep -il 'error' $D/*.log | wc -l` logs with an error" >> $out
end

# ---- plots and summary of the nominal
mkdir -p $O/plots
foreach s ( A B )
  root -l -b -q 'plots/plot_raa.C("'$C'/NOM/step8_'$s'.root","'$s'","'$O'/plots/NOM_'$s'","'$ISO_TAG'")' >& $O/plots/plot_$s.log
  echo "" >> $out
  echo "=== NOM, scheme $s" >> $out
  grep "scheme\|vertex fraction\|== \|R_AA\|<T_AA>\|R_CP\|ERROR" $C/NOM/step8_$s.log >> $out
end
echo "" >> $out
echo "=== NOM step 6 (purity per class)" >> $out
grep "== \|skipped\|ERROR" $C/NOM/step6.log >> $out
echo "plots: `\ls $O/plots/*.png | wc -l` PNG files in $O/plots" >> $out
echo "done" >> $out
cat $out
