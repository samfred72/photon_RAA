// cw_derive.C — centrality weights of the signal simulation:
//   w(c_i) = p_DATA(c_i) / p_SIM(c_i) in 16 slices of 5 % over 0-80 %,
// each p the h_centrality_tight_iso distribution (calib/cw_fill.C) normalised to unit area over 0-80 %.
// Writes <stem>.txt ("lo hi weight" per slice, read by sim/step7_fill.C) and <stem>.png, and prints the weights next to
// the reference working-point weights.
//
// Usage: root -l -b -q 'calib/cw_derive.C("<data merged>","<simulation merged>","<out stem>")'

#include <TCanvas.h>
#include <TFile.h>
#include <TGraph.h>
#include <TH1.h>
#include <TLegend.h>
#include <TStyle.h>

#include <cstdio>
#include <string>
#include <vector>

void cw_derive(const char* dataFile, const char* simFile, const char* outStem, const char* kind = "signal")
{
  // the PPG12 working point (config_pj_auau_..._mbdcalo_cw_..., photonjet.centrality_weights_signal, or with
  // kind = "inclusive" (version 2, 2026-11-15) photonjet.centrality_weights_inclusive, the jet samples)
  const bool incl = std::string(kind) == "inclusive";
  const double refSig[16] = {3.25079, 2.38966, 1.8916, 1.51364, 1.30394, 1.03564, 0.756647, 0.603402,
                             0.466559, 0.347396, 0.238313, 0.195195, 0.10888, 0.0883179, 0.0509975, 0.0381916};
  const double refIncl[16] = {2.631, 2.20286, 1.672, 1.33285, 1.27368, 1.10226, 0.632491, 0.702851,
                              0.483281, 0.347495, 0.275034, 0.241596, 0.121442, 0.107399, 0.0621314, 0.0363163};
  const double* refw = incl ? refIncl : refSig;
  TFile fd(dataFile), fs(simFile);
  TH1* hd = (TH1*)fd.Get("h_centrality_tight_iso");
  TH1* hs = (TH1*)fs.Get("h_centrality_tight_iso");
  if (!hd || !hs) { std::printf("missing h_centrality_tight_iso\n"); return; }

  auto slices = [](TH1* h) {
    std::vector<double> p(16, 0.);
    for (int i = 1; i <= h->GetNbinsX(); ++i) {
      const double c = h->GetBinCenter(i);
      if (c >= 0 && c < 80) p[int(c / 5)] += h->GetBinContent(i);
    }
    double sum = 0;
    for (double x : p) sum += x;
    for (double& x : p) x /= sum;
    return p;
  };
  const std::vector<double> pd = slices(hd), ps = slices(hs);
  std::printf("entries: data %.0f, signal %.0f\n", hd->GetEntries(), hs->GetEntries());
  std::printf("slice   p_DATA   p_signal   w_signal   PPG12      ratio\n");
  std::vector<double> w(16);
  for (int i = 0; i < 16; ++i) {
    w[i] = ps[i] > 0 ? pd[i] / ps[i] : 1.;
    std::printf("%2d-%2d   %.4f   %.4f     %8.5f   %8.5f   %.4f\n", 5 * i, 5 * i + 5, pd[i], ps[i], w[i], refw[i], w[i] / refw[i]);
  }
  std::printf("  centrality_weights_%s: [", incl ? "inclusive" : "signal");
  for (int i = 0; i < 16; ++i) std::printf("%s%.6g", i ? ", " : "", w[i]);
  std::printf("]\n");

  FILE* f = std::fopen(Form("%s.txt", outStem), "w");
  std::fprintf(f, "# centrality weights of the %s simulation, cw_derive.C (method of the PPG12 derive_cw.C)\n", incl ? "inclusive (jet)" : "signal");
  std::fprintf(f, "# data: %s\n# simulation: %s\n", dataFile, simFile);
  for (int i = 0; i < 16; ++i) std::fprintf(f, "%d %d %.6g\n", 5 * i, 5 * i + 5, w[i]);
  std::fclose(f);

  gStyle->SetOptStat(0);
  TCanvas cv("cv", "", 900, 650);
  cv.SetLogy();
  TGraph gNew(16), gRef(16);
  for (int i = 0; i < 16; ++i) { gNew.SetPoint(i, 5 * i + 2.5, w[i]); gRef.SetPoint(i, 5 * i + 2.5, refw[i]); }
  gRef.SetTitle(Form("Centrality weights of the %s simulation;centrality [%%];p_{DATA} / p_{SIM}", incl ? "inclusive (jet)" : "signal"));
  gRef.SetMarkerStyle(24); gRef.SetMarkerColor(kRed); gRef.SetLineColor(kRed);
  gNew.SetMarkerStyle(20); gNew.SetMarkerColor(kBlack);
  gRef.Draw("APL");
  gNew.Draw("P same");
  TLegend lg(0.55, 0.75, 0.88, 0.88);
  lg.SetBorderSize(0);
  lg.AddEntry(&gRef, "PPG12 working point", "lp");
  lg.AddEntry(&gNew, "this derivation", "p");
  lg.Draw();
  cv.Print(Form("%s.png", outStem));
  std::printf("Wrote %s.txt and %s.png\n", outStem, outStem);
}
