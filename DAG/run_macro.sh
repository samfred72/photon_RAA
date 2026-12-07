#!/bin/bash
# Condor job wrapper (DAG/run_macro.sh): run_macro.sh <macrodir> <macro> <arg or -> <output file name in hists/>
# Runs root -b -q '<macrodir>/<macro>.C("<arg>")' (or with no argument for "-") and fails unless hists/<output> was
# (re)written by this job, since the macros only print a message on errors.
# (names chosen so sourcing sphenix_setup.sh, which uses $arg internally, cannot overwrite them)
rm_macrodir=$1 rm_macro=$2 rm_arg=$3 rm_outname=$4
source /opt/sphenix/core/bin/sphenix_setup.sh -n new >/dev/null 2>&1
out=$(dirname "$rm_macrodir")/hists/$rm_outname
echo "host $(hostname) macro $rm_macro($rm_arg) output $out start $(date -Is)"
stamp=$(mktemp); trap 'rm -f "$stamp"' EXIT
if [ "$rm_arg" = "-" ]; then call="$rm_macrodir/$rm_macro.C"; else call="$rm_macrodir/$rm_macro.C(\"$rm_arg\")"; fi
root -b -q -l "$call"
rc=$?
if [ $rc -ne 0 ]; then echo "root failed rc=$rc"; exit $rc; fi
if [ ! -s "$out" ] || [ ! "$out" -nt "$stamp" ]; then echo "$rm_macro did not write $out"; exit 1; fi
echo "done $(date -Is) $(stat -c %s "$out") bytes"
