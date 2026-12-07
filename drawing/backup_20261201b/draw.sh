#!/bin/bash
# Draw the spectra, ratio-to-A and purity PDFs (drawing/pdfs) from the files in hists/. Run on SDCC.
source /opt/sphenix/core/bin/sphenix_setup.sh -n new >/dev/null 2>&1
cd "$(dirname "$(readlink -f "$0")")"
mkdir -p pdfs
root -b -q -l draw_photon_raa.C 2>&1 | grep -v "^Processing\|^Info in <TCanvas::Print>"
ls -1 pdfs/*.pdf
