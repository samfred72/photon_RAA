// mbdcalo_derive.C — derives the MBD-calorimeter core band from the merged mbdcalo_fill.C outputs with the unchanged
// derive() of MbdCaloCoreCut.h (external/, see external/README.md), and compares it with the producer's frozen band.
// Output: <prefix>/mbdcalo_band.yaml (families data, phosim and, with a 4th argument, jetsim; the format that
// common/MbdCaloBand.h reads), the share of events each band removes per class, and one PNG per family.
//
// Usage: root -l -b -q 'calib/mbdcalo_derive.C("<data merged>","<photon simulation merged>","<out prefix>")'

#include "../external/MbdCaloCoreCut.h"

#include <TCanvas.h>
#include <TFile.h>
#include <TGraph.h>
#include <TH2D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TStyle.h>

#include <fstream>
#include <iostream>
#include <memory>

namespace mbdderive {
// Share of the entries of h outside the band (bin centres)
inline double removedShare(const TH2D* h, const mbdcalo::Band& b)
{
  double all = 0, out = 0;
  for (int i = 1; i <= h->GetNbinsX(); ++i)
    for (int j = 1; j <= h->GetNbinsY(); ++j) {
      const double w = h->GetBinContent(i, j);
      if (w <= 0) continue;
      all += w;
      if (!b.pass(h->GetXaxis()->GetBinCenter(i), h->GetYaxis()->GetBinCenter(j))) out += w;
    }
  return all > 0 ? out / all : 0;
}
// Draws mean and mean +- 3.5 sigma; returns the mean curve for the legend
inline TGraph* drawBand(const mbdcalo::Band& b, int color, int style)
{
  const int n = 100;
  TGraph *gm = new TGraph(n), *gl = new TGraph(n), *gh = new TGraph(n);
  for (int i = 0; i < n; ++i) {
    const double q = b.domainHigh * (i + 0.5) / n, x = q / 1000.;
    const double mu = b.mean->Eval(x), s = b.width->Eval(x);
    gm->SetPoint(i, q, mu);
    gl->SetPoint(i, q, mu - 3.5 * s);
    gh->SetPoint(i, q, mu + 3.5 * s);
  }
  for (TGraph* g : {gm, gl, gh}) { g->SetLineColor(color); g->SetLineWidth(2); g->SetLineStyle(style); g->Draw("L same"); }
  return gm;
}
}  // namespace mbdderive

void mbdcalo_derive(const char* dataFile, const char* simFile, const char* outPrefix = "mbdcalo", const char* jetFile = "")
{
  // Version 2 (2026-11-15): optional jet-simulation input -> family jetsim too (for the closure)
  gStyle->SetOptStat(0);
  const char* families[3] = {"data", "phosim", "jetsim"};
  const char* files[3] = {dataFile, simFile, jetFile};
  const int nFam = (jetFile && jetFile[0]) ? 3 : 2;
  const char* cls[3] = {"c0_20", "c20_50", "c50_80"};
  std::ofstream yaml(Form("%s_band.yaml", outPrefix));
  yaml << "# MBD-calorimeter core band re-derived on collaborator_v3 with mbdcalo::derive() (MbdCaloCoreCut.h)\n";

  for (int fam = 0; fam < nFam; ++fam) {
    TFile f(files[fam]);
    TH2D* h = (TH2D*)f.Get("h_mbdcalo");
    if (!h) { std::cout << "missing h_mbdcalo in " << files[fam] << "\n"; continue; }
    std::cout << "\n=== " << families[fam] << ": " << h->GetEntries() << " events ===\n";

    std::unique_ptr<mbdcalo::Band> nb;
    try {
      nb = std::make_unique<mbdcalo::Band>(mbdcalo::derive(*h, Form("v3_%s", families[fam])));
    } catch (const std::exception& e) {
      std::cout << "derive() failed: " << e.what() << "\n";
      continue;
    }
    const mbdcalo::Band ob = mbdcalo::loadCalibration(families[fam]);

    std::cout << "New band (Q/1000 cubics), loadCalibration() format:\n  mean  = {{";
    for (int i = 0; i < 4; ++i) std::cout << Form("%.8f%s", nb->mean->GetParameter(i), i < 3 ? ", " : "}};\n");
    std::cout << "  sigma = {{";
    for (int i = 0; i < 4; ++i) std::cout << Form("%.8f%s", nb->width->GetParameter(i), i < 3 ? ", " : "}};\n");
    std::cout << Form("  fitLow = %.1f, fitHigh = %.1f, domainHigh = %.1f\n", nb->fitLow, nb->fitHigh, nb->domainHigh);

    yaml << families[fam] << ":\n  mean: [";
    for (int i = 0; i < 4; ++i) yaml << Form("%.10g%s", nb->mean->GetParameter(i), i < 3 ? ", " : "]\n");
    yaml << "  sigma: [";
    for (int i = 0; i < 4; ++i) yaml << Form("%.10g%s", nb->width->GetParameter(i), i < 3 ? ", " : "]\n");
    yaml << Form("  fit_low: %.1f\n  fit_high: %.1f\n  domain_high: %.1f\n", nb->fitLow, nb->fitHigh, nb->domainHigh);

    std::cout << "Share of events removed      old frozen band   new v3 band\n";
    std::cout << Form("  0-80%%                         %6.2f %%        %6.2f %%\n",
                      100 * mbdderive::removedShare(h, ob), 100 * mbdderive::removedShare(h, *nb));
    for (int c = 0; c < 3; ++c) {
      TH2D* hc = (TH2D*)f.Get(Form("h_mbdcalo_%s", cls[c]));
      if (!hc) continue;
      std::cout << Form("  %-8s                      %6.2f %%        %6.2f %%\n", cls[c],
                        100 * mbdderive::removedShare(hc, ob), 100 * mbdderive::removedShare(hc, *nb));
    }

    TCanvas cv("cv", "", 1000, 760);
    cv.SetLogz();
    cv.SetRightMargin(0.13);
    cv.SetLeftMargin(0.12);
    const bool isData = (fam == 0);
    h->SetTitle(Form("%s;MBD charge sum;total calorimeter energy [GeV]",
                     isData ? "Au+Au data, collaborator_v3" : fam == 1 ? "Embedded photon simulation (Photon12+20), collaborator_v3"
                                                                        : "Embedded jet simulation (Jet12-40), collaborator_v3"));
    h->GetXaxis()->SetRangeUser(0, 2200);
    h->GetYaxis()->SetTitleOffset(1.4);
    h->Draw("colz");
    TGraph* go = mbdderive::drawBand(ob, kRed, 2);
    TGraph* gn = mbdderive::drawBand(*nb, kBlack, 1);
    TLegend* lg = new TLegend(0.14, 0.70, 0.62, 0.88);
    lg->SetBorderSize(0);
    lg->SetFillStyle(1001);
    lg->SetFillColor(kWhite);
    lg->SetTextSize(0.028);
    lg->AddEntry(go, "frozen band mbd_calo_cubic_20261020 (v2 calibration)", "l");
    lg->AddEntry(gn, "band re-derived on v3, same derive() method", "l");
    lg->AddEntry((TObject*)nullptr, "lines: mean and mean #pm 3.5 #sigma_{core}", "");
    lg->Draw();
    TLatex tx;
    tx.SetNDC();
    tx.SetTextSize(0.026);
    tx.DrawLatex(0.14, 0.66, isData ? "bit 23 (Photon 12 GeV + MBD), MB classifier, |z| < 10 cm, 0-80%"
                                    : "sample ownership, MB classifier, |z| < 10 cm, 0-80%, unweighted");
    tx.DrawLatex(0.14, 0.62, Form("events %.3g; removed: old %.2f %%, new %.2f %%", h->GetEntries(),
                                  100 * mbdderive::removedShare(h, ob), 100 * mbdderive::removedShare(h, *nb)));
    cv.Print(Form("%s_%s.png", outPrefix, families[fam]));
  }
  yaml.close();
  std::cout << "\nWrote " << outPrefix << "_band.yaml and " << outPrefix << "_<family>.png\n";
}
