// plot_raa.C — R_AA (unfolded: filled, bin-by-bin: open) per centrality class and R_CP from one step8_raa.C output.
// Gray box at 1: the <T_AA> uncertainty of the class (h_taa_scheme). Writes <prefix>_raa.png and <prefix>_rcp.png and
// prints every point.
//
// Usage: root -l -b -q 'plots/plot_raa.C("output/<tag>/chain/NOM/step8_B.root","B","output/<tag>/plots/NOM_B","v4")'

#include <TCanvas.h>
#include <TFile.h>
#include <TGraphErrors.h>
#include <TH1.h>
#include <TH1D.h>
#include <TPad.h>

#include <iostream>
#include <memory>
#include <string>
#include <vector>

#include "../common/CentClasses.h"
#include "../common/PlotStyle.h"

namespace plotraa {
int nFrames = 0;
void frame(double yLo, double yHi, const char* yTitle)
{
  TH1D* f = new TH1D(Form("frame_%d", nFrames++), "", 1, 15, 33);
  f->SetMinimum(yLo);
  f->SetMaximum(yHi);
  f->GetXaxis()->SetTitle("E_{T}^{#gamma} [GeV]");
  f->GetYaxis()->SetTitle(yTitle);
  f->GetXaxis()->SetTitleSize(0.05);
  f->GetYaxis()->SetTitleSize(0.055);
  f->GetXaxis()->SetLabelSize(0.045);
  f->GetYaxis()->SetLabelSize(0.045);
  f->GetYaxis()->SetTitleOffset(1.25);
  f->Draw("axis");
}
void print(const char* what, const TH1* h)
{
  std::cout << Form("  %-26s", what);
  for (int b = 1; b <= h->GetNbinsX(); ++b)
    if (h->GetBinContent(b) > 0)
      std::cout << Form("  %.0f-%.0f: %.3f+-%.3f", h->GetBinLowEdge(b), h->GetXaxis()->GetBinUpEdge(b), h->GetBinContent(b), h->GetBinError(b));
  std::cout << "\n";
}
}  // namespace plotraa

void plot_raa(const char* step8File, const char* scheme, const char* outPrefix, const char* label = "")
{
  pst::setup();
  TH1::AddDirectory(false);
  std::unique_ptr<TFile> f(TFile::Open(step8File));
  if (!f || f->IsZombie()) { std::cout << "ERROR: cannot open " << step8File << "\n"; return; }
  const std::vector<int> cls = centcls::scheme(scheme);
  const int n = cls.size();
  TH1* hTaa = (TH1*)f->Get("h_taa_scheme");
  const int col = pst::colVersion(4);

  for (int what = 0; what < 2; ++what) {   // 0: R_AA, 1: R_CP
    const int nPan = what == 0 ? n : n - 1;
    TCanvas cv(Form("cv%d", what), "", 480 * nPan, 520);
    cv.cd();
    std::cout << "\n" << (what == 0 ? "R_AA" : "R_CP (against " + centcls::label(cls.back()) + ")") << ", " << step8File << "\n";
    for (int k = 0; k < nPan; ++k) {
      cv.cd();
      TPad* p = new TPad(Form("p%d_%d", what, k), "", k / double(nPan), 0, (k + 1) / double(nPan), 0.92);
      p->SetLeftMargin(0.16); p->SetRightMargin(0.03); p->SetBottomMargin(0.13); p->SetTopMargin(0.03);
      p->Draw();
      p->cd();
      plotraa::frame(0, 1.8, what == 0 ? "R_{AA}" : "R_{CP}");
      pst::unityLine(15, 33);
      if (what == 0 && hTaa && hTaa->GetBinContent(k + 1) > 0) pst::taaBox(33, hTaa->GetBinError(k + 1) / hTaa->GetBinContent(k + 1));
      const std::string base = what == 0 ? "h_raa" : "h_rcp";
      TH1* hu = (TH1*)f->Get(Form("%s_unfolded_%d", base.c_str(), cls[k]));
      TH1* hb = (TH1*)f->Get(Form("%s_%d", base.c_str(), cls[k]));
      if (!hu || !hb) { std::cout << "ERROR: no " << base << "(_unfolded)_" << cls[k] << "\n"; return; }
      TGraphErrors* gb = pst::graph(hb, 0.3);
      TGraphErrors* gu = pst::graph(hu, -0.3);
      for (auto* g : {gb, gu}) { g->SetMarkerColor(col); g->SetLineColor(col); g->SetLineWidth(2); g->SetMarkerSize(1.3); }
      gb->SetMarkerStyle(24);
      gu->SetMarkerStyle(20);
      gb->Draw("P same");
      gu->Draw("P same");
      pst::text(0.21, 0.88, centcls::label(cls[k]), 0.06);
      if (k == 0) {
        pst::text(0.21, 0.81, "#bullet unfolded   #circ bin-by-bin", 0.045);
      }
      plotraa::print((centcls::label(cls[k]) + " unfolded").c_str(), hu);
      plotraa::print((centcls::label(cls[k]) + " bin-by-bin").c_str(), hb);
    }
    cv.cd();
    pst::text(0.01, 0.955, std::string("#bf{sPHENIX} Internal   Au+Au #sqrt{s_{NN}} = 200 GeV, isolated photons   ") + label, 0.035);
    cv.Print(Form("%s_%s.png", outPrefix, what == 0 ? "raa" : "rcp"));
  }
}
