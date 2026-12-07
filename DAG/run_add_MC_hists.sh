#!/bin/bash
# Condor job wrapper (DAG/run_add_MC_hists.sh): run_add_MC_hists.sh <macrodir> <lane>
# Runs add_MC_hists.C for one p+p simulation lane and fails unless hists/<lane>_weighted_hists.root was (re)written
# by this job, since add_MC_hists.C only prints a message on errors.
macrodir=$1 lane=$2
source /opt/sphenix/core/bin/sphenix_setup.sh -n new >/dev/null 2>&1
out=$(dirname "$macrodir")/hists/${lane}_weighted_hists.root
echo "host $(hostname) lane $lane output $out start $(date -Is)"
stamp=$(mktemp); trap 'rm -f "$stamp"' EXIT
root -b -q -l "$macrodir/add_MC_hists.C(\"$lane\")"
rc=$?
if [ $rc -ne 0 ]; then echo "root failed rc=$rc"; exit $rc; fi
if [ ! -s "$out" ] || [ ! "$out" -nt "$stamp" ]; then echo "add_MC_hists did not write $out"; exit 1; fi
echo "done $(date -Is) $(stat -c %s "$out") bytes"
