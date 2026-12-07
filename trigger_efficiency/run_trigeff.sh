#!/bin/bash
# Condor job wrapper: run_trigeff.sh <codedir> <run> <listfile> <outfile>
# Runs trigeff (compiled, ./build.sh) on one Au+Au data run, writing to the job's scratch directory first and moving the
# file into place only on success, so a file at <outfile> is always complete.
codedir=$1 run=$2 list=$3 outf=$4
source /opt/sphenix/core/bin/sphenix_setup.sh -n new >/dev/null 2>&1
scratch=${_CONDOR_SCRATCH_DIR:-$(mktemp -d)}
tmp=$scratch/trigeff_${run}.root
echo "host $(hostname) run $run start $(date -Is)"
"$codedir/trigeff" --list "$list" --out "$tmp"
rc=$?
if [ $rc -ne 0 ] || [ ! -s "$tmp" ]; then echo "trigeff failed rc=$rc"; rm -f "$tmp"; exit 1; fi
mkdir -p "$(dirname "$outf")"
cp "$tmp" "$outf.part" && mv -f "$outf.part" "$outf"
rc=$?
rm -f "$tmp"
echo "done rc=$rc $(date -Is) $(stat -c %s "$outf" 2>/dev/null) bytes"
exit $rc
