#!/bin/bash
# Condor job wrapper (DAG/run_puritymaker.sh): run_puritymaker.sh <macrodir> <species>
# Runs puritymaker.C for one species (pp or auau) and fails unless hists/purity_<species>.root was (re)written
# by this job, since puritymaker.C only prints a message on errors.
macrodir=$1 species=$2
source /opt/sphenix/core/bin/sphenix_setup.sh -n new >/dev/null 2>&1
out=$(dirname "$macrodir")/hists/purity_${species}.root
echo "host $(hostname) species $species output $out start $(date -Is)"
stamp=$(mktemp); trap 'rm -f "$stamp"' EXIT
root -b -q -l "$macrodir/puritymaker.C(\"$species\")"
rc=$?
if [ $rc -ne 0 ]; then echo "root failed rc=$rc"; exit $rc; fi
if [ ! -s "$out" ] || [ ! "$out" -nt "$stamp" ]; then echo "puritymaker did not write $out"; exit 1; fi
echo "done $(date -Is) $(stat -c %s "$out") bytes"
