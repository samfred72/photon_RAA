#!/bin/bash
# Merge the per-run outputs into output/trigeff_auau_merged.root, leaving out the manifest's nominal-analysis
# exclusions (prior_nominal_veto_runs, mbd_problem_runs). Reports runs whose output is missing.
# Usage: ./merge.sh      then: root -b -q make_trigeff.C
source /opt/sphenix/core/bin/sphenix_setup.sh -n new >/dev/null 2>&1
D=/sphenix/user/samfred/projects/photon_raa/trigger_efficiency
M=/sphenix/tg/tg01/bulk/jbennett/thesisAna/recoiljets/collaborator_v3/RELEASE_MANIFEST.json
excl=$(python3 -c "import json; e=json.load(open('$M'))['nominal_analysis_exclusions']; print(' '.join(str(r) for r in e['prior_nominal_veto_runs']+e['mbd_problem_runs']))")
list=$D/output/merge_inputs.txt; : > $list
nmiss=0; nexcl=0
while read run lf out; do
  if [[ " $excl " == *" $run "* ]]; then nexcl=$((nexcl+1)); continue; fi
  if [ -s "$out" ]; then echo "$out" >> $list; else nmiss=$((nmiss+1)); echo "missing: $run"; fi
done < $D/jobs_auau_data.txt
echo "merging $(wc -l < $list) runs ($nexcl excluded by the manifest, $nmiss missing)"
hadd -f -k $D/output/trigeff_auau_merged.root @$list > $D/output/merge.log 2>&1
rc=$?; echo "hadd rc=$rc (log: $D/output/merge.log)"; exit $rc
