#!/bin/bash
# Draw the trigger-efficiency PDFs (pdfs/) from output/trigeff_auau.root. Run on SDCC.
# Usage: ./draw_trigeff.sh [vz10|vz60|all]     (vertex selection; default vz10)
source /opt/sphenix/core/bin/sphenix_setup.sh -n new >/dev/null 2>&1
cd "$(dirname "$(readlink -f "$0")")"
sel=${1:-vz10}
root -b -q -l "draw_trigeff.C(\"$sel\")" 2>&1 | grep -v "^Processing\|^Info in <TCanvas::Print>"
ls -1 pdfs/*_${sel}.pdf
