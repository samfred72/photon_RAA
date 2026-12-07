#!/bin/bash
# Condor job wrapper (DAG/run_make_spectra.sh): run_make_spectra.sh <macrodir> <species>
# Runs make_spectra.C for one species (pp or auau) and fails unless hists/spectra_<species>.root was (re)written
# by this job, since make_spectra.C only prints a message on errors.
macrodir=$1 species=$2
source /opt/sphenix/core/bin/sphenix_setup.sh -n new >/dev/null 2>&1
out=$(dirname "$macrodir")/hists/spectra_${species}.root
echo "host $(hostname) species $species output $out start $(date -Is)"
stamp=$(mktemp); trap 'rm -f "$stamp"' EXIT
root -b -q -l "$macrodir/make_spectra.C(\"$species\")"
rc=$?
if [ $rc -ne 0 ]; then echo "root failed rc=$rc"; exit $rc; fi
if [ ! -s "$out" ] || [ ! "$out" -nt "$stamp" ]; then echo "make_spectra did not write $out"; exit 1; fi
echo "done $(date -Is) $(stat -c %s "$out") bytes"
