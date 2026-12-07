#!/bin/bash
# Build jobs_auau_data.txt (one line per run: run listfile outfile) from the skimmer's per-run input lists
# (skimmer/keep_work/joblists/auau_data/<run>.txt, made from the collaborator_v3 RELEASE_MANIFEST.json).
# Usage: ./make_jobs.sh            then: condor_submit trigeff.sub
# Outputs are histograms (not trees), so they stay here, not on tg: output/runs/<run>.root
set -e
D=/sphenix/user/samfred/projects/photon_raa/trigger_efficiency
L=/sphenix/user/samfred/projects/photon_raa/skimmer/keep_work/joblists/auau_data
mkdir -p $D/logs $D/output/runs
: > $D/jobs_auau_data.txt
for f in $(ls $L/*.txt | sort -V); do
  run=$(basename $f .txt)
  echo "$run $f $D/output/runs/$run.root" >> $D/jobs_auau_data.txt
done
echo "wrote $D/jobs_auau_data.txt with $(wc -l < $D/jobs_auau_data.txt) runs"
