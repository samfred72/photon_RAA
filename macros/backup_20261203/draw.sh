#!/bin/bash
# Draw the spectra, ratio-to-A, purity and (if hists/raa.root exists) R_AA PDFs (drawing/pdfs) from hists/. Run on SDCC.
source /opt/sphenix/core/bin/sphenix_setup.sh -n new >/dev/null 2>&1
cd "$(dirname "$(readlink -f "$0")")"
mkdir -p pdfs
root -b -q -l draw_photon_raa.C 2>&1 | grep -v "^Processing\|^Info in <TCanvas::Print>"
[ -s ../hists/raa.root ] && root -b -q -l draw_raa.C 2>&1 | grep -v "^Processing\|^Info in <TCanvas::Print>"
ls -1 pdfs/*.pdf
