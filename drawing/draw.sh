#!/bin/bash
# Draw the spectra, ratio-to-A, purity and (if hists/raa.root exists) R_AA PDFs (drawing/pdfs) from hists/. Run on SDCC.
source /opt/sphenix/core/bin/sphenix_setup.sh -n new >/dev/null 2>&1
cd "$(dirname "$(readlink -f "$0")")"
mkdir -p pdfs
root -b -q -l draw_photon_raa.C 2>&1 | grep -v "^Processing\|^Info in <TCanvas::Print>"
[ -s ../hists/raa.root ] && root -b -q -l draw_raa.C 2>&1 | grep -v "^Processing\|^Info in <TCanvas::Print>"
[ -s ../hists/raa.root ] && root -b -q -l draw_raa_factors.C 2>&1 | grep -v "^Processing\|^Info in <TCanvas::Print>"
[ -s ../hists/ppg12_compare.root ] && root -b -q -l draw_ppg12_compare.C 2>&1 | grep -v "^Processing\|^Info in <TCanvas::Print>"
[ -s ../hists/vtxeff_pp.root ] && root -b -q -l draw_vtx_eff_pp.C 2>&1 | grep -v "^Processing\|^Info in <TCanvas::Print>"
[ -s ../hists/zacc_pp.root ] && root -b -q -l draw_zacc_pp.C 2>&1 | grep -v "^Processing\|^Info in <TCanvas::Print>"
[ -s ../hists/trig27_31_pp.root ] && root -b -q -l draw_trig27_31.C 2>&1 | grep -v "^Processing\|^Info in <TCanvas::Print>"
[ -f ../hists/trigeff_abcd_auau.root ] && root -b -q draw_trigeff_abcd.C
ls -1 pdfs/*.pdf
