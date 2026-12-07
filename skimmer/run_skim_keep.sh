#!/bin/bash
# Condor job wrapper for skim_keep: run_skim_keep.sh <codedir> <lane> <group> <tag> <listfile> <outfile>
# (the same job-line format as run_skim.sh, so make_joblists and check_jobs work unchanged).
# Writes to the job's scratch directory first and moves the file into place only on success,
# so a file at <outfile> is always complete.
set -o pipefail
codedir=$1 lane=$2 group=$3 tag=$4 list=$5 outf=$6

source /opt/sphenix/core/bin/sphenix_setup.sh -n new >/dev/null 2>&1

scratch=${_CONDOR_SCRATCH_DIR:-$(mktemp -d)}
tmp=$scratch/skim_${tag}.root
echo "host $(hostname) lane $lane group $group tag $tag start $(date -Is)"

"$codedir/skim_keep" --list "$list" --out "$tmp"
rc=$?
if [ $rc -ne 0 ]; then
  echo "skim_keep failed rc=$rc"; rm -f "$tmp"; exit $rc
fi

mkdir -p "$(dirname "$outf")"
cp "$tmp" "$outf.part" && mv -f "$outf.part" "$outf"
rc=$?
rm -f "$tmp"
echo "done rc=$rc $(date -Is) $(stat -c %s "$outf" 2>/dev/null) bytes"
exit $rc
