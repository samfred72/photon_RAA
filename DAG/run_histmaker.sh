#!/bin/bash
# Condor job wrapper (DAG/run_histmaker.sh): run_histmaker.sh <macrodir> <infile>
# Runs histmaker.C on one skim and fails unless hists/<name>_hists.root was (re)written by this job,
# since histmaker.C only prints a message on errors.
macrodir=$1 infile=$2
source /opt/sphenix/core/bin/sphenix_setup.sh -n new >/dev/null 2>&1
out=$(dirname "$macrodir")/hists/$(basename "$infile" .root)_hists.root
echo "host $(hostname) input $infile output $out start $(date -Is)"
stamp=$(mktemp); trap 'rm -f "$stamp"' EXIT
root -b -q -l "$macrodir/histmaker.C(\"$infile\")"
rc=$?
if [ $rc -ne 0 ]; then echo "root failed rc=$rc"; exit $rc; fi
if [ ! -s "$out" ] || [ ! "$out" -nt "$stamp" ]; then echo "histmaker did not write $out"; exit 1; fi
echo "done $(date -Is) $(stat -c %s "$out") bytes"
