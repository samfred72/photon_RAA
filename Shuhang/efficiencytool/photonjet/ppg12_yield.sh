#!/usr/bin/env bash
# PPG12's cross section from the merged spectrum outputs of one config, as oneforall.sh does it:
# WritePPG12Inputs.C makes the files CalculatePhotonYield.C reads, then its closure pass on the inclusive
# simulation and its data pass run. Results: <output.final_outfile>_<var_type>[_mc].root.
#
#   ./ppg12_yield.sh <config.yaml>
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
[[ $# -eq 1 ]] || { sed -n '2,6p' "$0" >&2; exit 2; }
CONFIG="$(readlink -e "$1")" || { echo "missing config $1" >&2; exit 1; }

(cd "$HERE" && root -l -b -q "histmakers/WritePPG12Inputs.C(\"$CONFIG\")")
cd "$HERE/.."
root -l -b -q "CalculatePhotonYield.C(\"$CONFIG\", true)"
root -l -b -q "CalculatePhotonYield.C(\"$CONFIG\", false)"
