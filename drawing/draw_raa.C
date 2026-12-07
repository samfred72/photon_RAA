// draw_raa.C: drawing only. Reads hists/raa.root (macros/compute_raa.C) and hists/purity_auau.root,
// hists/purity_pp.root (macros/puritymaker.C) and writes to drawing/pdfs:
//   raa_classes.pdf         R_AA in the four centrality.h classes (2x2)
//   raa_0_80.pdf            R_AA in 0-80%
//   rcp.pdf                 R_CP of classes 0-2 relative to class 3 (centrality.h)
//   spectra_corrected.pdf   p+p dsigma/dpT and Au+Au (1/N_evt) dN/dpT / T_AA per class
//   corrections.pdf         efficiency x migration (p+p and Au+Au classes) and trigger efficiency
//   purity_classes.pdf      region-A purity per class and p+p
// Usage: root -b -q draw_raa.C      (or ./draw.sh)
// Statistical errors are on the points; the partial systematic (simulation statistics, trigger efficiency) is drawn
// as boxes, the T_AA uncertainty as a box at R_AA = 1. Neither includes the systematics not yet evaluated.

#include "../macros/centrality.h"

namespace dr {

TCanvas * canvas(const char * n, int w = 800, int h = 650) {
  TCanvas * c = new TCanvas(n, n, w, h);
  c->SetLeftMargin(0.15), c->SetRightMargin(0.04), c->SetTopMargin(0.07), c->SetBottomMargin(0.13);
  return c;
}
void pad(TVirtualPad * p) { p->SetLeftMargin(0.16), p->SetRightMargin(0.04), p->SetTopMargin(0.06), p->SetBottomMargin(0.14); }
void label(const char * sys, const char * extra = "", double x = 0.20, double y = 0.86, double size = 0.042) {
  TLatex l;
  l.SetNDC(), l.SetTextSize(size);
  l.DrawLatex(x, y, "#bf{#it{sPHENIX}} Internal");
  l.DrawLatex(x, y - 1.3 * size, sys);
  if (TString(extra) != "") l.DrawLatex(x, y - 2.6 * size, extra);
}
// drop non-finite points (NaN poisons ROOT's auto-ranging)
void sanitize(TGraphAsymmErrors * g) {
  for (int i = g->GetN() - 1; i >= 0; i--)
    if (!std::isfinite(g->GetPointY(i)) || !std::isfinite(g->GetErrorYlow(i)) || !std::isfinite(g->GetErrorYhigh(i))) g->RemovePoint(i);
}
TGraphAsymmErrors * getg(TFile * f, const TString & n) {
  auto * g = (TGraphAsymmErrors *)f->Get(n);
  if (!g) { printf("draw_raa: missing %s in %s\n", n.Data(), f->GetName()); return nullptr; }
  g = (TGraphAsymmErrors *)g->Clone();
  sanitize(g);
  return g;
}
TH1 * frame(double x0, double x1, double y0, double y1, const char * xt, const char * yt, double ts = 0.05) {
  TH1 * h = gPad->DrawFrame(x0, y0, x1, y1);
  h->GetXaxis()->SetTitle(xt), h->GetYaxis()->SetTitle(yt);
  h->GetXaxis()->SetTitleSize(ts), h->GetYaxis()->SetTitleSize(ts), h->GetXaxis()->SetLabelSize(ts * 0.85), h->GetYaxis()->SetLabelSize(ts * 0.85);
  h->GetXaxis()->SetTitleOffset(1.1), h->GetYaxis()->SetTitleOffset(1.4);
  return h;
}
void style(TGraph * g, int col, int mk) { g->SetLineColor(col), g->SetMarkerColor(col), g->SetMarkerStyle(mk), g->SetMarkerSize(1.2), g->SetLineWidth(2); }
void boxes(TGraphAsymmErrors * g, int col) { g->SetFillColorAlpha(col, 0.30), g->SetLineColor(col), g->SetLineWidth(0); g->Draw("2 same"); }

// one R_AA panel
void raaPanel(TFile * f, int k, double ts) {
  const TString sfx = centrality::suffix(k);
  frame(12, 34, 0, 2.0, "#it{p}_{T}^{#gamma} [GeV]", "#it{R}_{AA}", ts);
  TLine one(12, 1, 34, 1);
  one.SetLineStyle(2), one.DrawClone();
  auto * g = getg(f, "raa" + sfx), * gs = getg(f, "raa_sys" + sfx);
  auto * pT = (TParameter<double> *)f->Get("taa" + sfx), * pE = (TParameter<double> *)f->Get("taa_err" + sfx);
  if (pT && pE && pT->GetVal() > 0) {  // global T_AA box at R_AA = 1
    TBox b(32.6, 1 - pE->GetVal() / pT->GetVal(), 33.6, 1 + pE->GetVal() / pT->GetVal());
    b.SetFillColorAlpha(kGray + 1, 0.6), b.DrawClone();
  }
  if (gs) boxes(gs, kRed + 1);
  if (g) style(g, kRed + 1, 20), g->Draw("P same");
  label("Au+Au #sqrt{#it{s}_{NN}} = 200 GeV, " + centrality::label(k), "isolated #gamma, |#eta| < 0.7", 0.20, 0.87, ts * 0.85);
}

}  // namespace dr

void draw_raa() {
  using namespace dr;
  const TString base = gSystem->DirName(gSystem->DirName(gSystem->GetFromPipe("readlink -f " + TString(__FILE__))));
  const TString hd = base + "/hists", pd = base + "/drawing/pdfs";
  gSystem->mkdir(pd, true);
  gStyle->SetOptStat(0), gStyle->SetOptTitle(0), gStyle->SetEndErrorSize(0);
  TFile * f = TFile::Open(hd + "/raa.root");
  if (!f || f->IsZombie()) { printf("draw_raa: missing %s/raa.root (run compute_raa.C)\n", hd.Data()); return; }
  const int col[5] = {kRed + 1, kOrange + 7, kGreen + 2, kAzure + 2, kViolet + 1};
  const int mk[5] = {20, 21, 33, 34, 29};

  // ---- R_AA per class ----
  TCanvas * c = canvas("c_raa", 1100, 950);
  c->Divide(2, 2, 0.001, 0.001);
  for (int k = 0; k < 4; k++) { c->cd(k + 1); pad(gPad); raaPanel(f, k, 0.055); }
  c->Print(pd + "/raa_classes.pdf");
  TCanvas * c1 = canvas("c_raa080");
  raaPanel(f, 4, 0.05);
  TLatex note;
  note.SetNDC(), note.SetTextSize(0.030);
  note.DrawLatex(0.20, 0.20, "boxes: partial sys. (sim. stat., trigger eff.); grey: #it{T}_{AA}");
  c1->Print(pd + "/raa_0_80.pdf");

  // ---- R_CP: classes 0-2 relative to class 3 (centrality.h) ----
  TCanvas * cr = canvas("c_rcp");
  frame(12, 34, 0, 2.0, "#it{p}_{T}^{#gamma} [GeV]", "#it{R}_{CP} (/ " + centrality::label(3) + ")");
  TLine one(12, 1, 34, 1);
  one.SetLineStyle(2), one.DrawClone();
  TLegend * lr = new TLegend(0.55, 0.70, 0.94, 0.90);
  lr->SetBorderSize(0), lr->SetFillStyle(0), lr->SetTextSize(0.035);
  for (int k = 0; k < 3; k++) {
    const TString sfx = centrality::suffix(k);
    auto * g = getg(f, "rcp" + sfx), * gs = getg(f, "rcp_sys" + sfx);
    if (!g || !gs) continue;
    for (auto * gg : {g, gs}) for (int i = 0; i < gg->GetN(); i++) gg->SetPointX(i, gg->GetPointX(i) + 0.3 * (k - 1));
    for (int i = 0; i < gs->GetN(); i++) gs->SetPointEXlow(i, 0.25), gs->SetPointEXhigh(i, 0.25);
    if (auto * pE = (TParameter<double> *)f->Get("rcp_taa_err" + sfx)) {  // global T_AA-ratio boxes at 1, one per class
      TBox b(32.4 + 0.5 * k, 1 - pE->GetVal(), 32.8 + 0.5 * k, 1 + pE->GetVal());
      b.SetFillColorAlpha(col[k], 0.5), b.DrawClone();
    }
    boxes(gs, col[k]);
    style(g, col[k], mk[k]), g->Draw("P same");
    lr->AddEntry(g, centrality::label(k) + " / " + centrality::label(3), "p");
  }
  lr->Draw();
  label("Au+Au #sqrt{#it{s}_{NN}} = 200 GeV", "isolated #gamma, |#eta| < 0.7");
  cr->Print(pd + "/rcp.pdf");

  // ---- corrected spectra: p+p and Au+Au / T_AA ----
  TCanvas * c2 = canvas("c_spec");
  c2->SetLogy();
  auto * pp = getg(f, "xsec_pp"), * pps = getg(f, "xsec_pp_sys");
  double ymin = 1e30, ymax = 0;
  std::vector<TGraphAsymmErrors *> ga, gas;
  for (int k = 0; k < centrality::nclass; k++) {
    auto * g = getg(f, "yield_auau" + centrality::suffix(k)), * gs = getg(f, "yield_auau_sys" + centrality::suffix(k));
    auto * pT = (TParameter<double> *)f->Get("taa" + centrality::suffix(k));
    if (!g || !gs || !pT || !(pT->GetVal() > 0)) { ga.push_back(nullptr), gas.push_back(nullptr); continue; }
    g->Scale(1. / pT->GetVal()), gs->Scale(1. / pT->GetVal());
    ga.push_back(g), gas.push_back(gs);
  }
  for (auto * g : ga) if (g) for (int i = 0; i < g->GetN(); i++) ymin = std::min(ymin, g->GetPointY(i)), ymax = std::max(ymax, g->GetPointY(i));
  if (pp) for (int i = 0; i < pp->GetN(); i++) ymin = std::min(ymin, pp->GetPointY(i)), ymax = std::max(ymax, pp->GetPointY(i));
  if (ymax > 0) {
    frame(12, 34, ymin * 0.2, ymax * 30, "#it{p}_{T}^{#gamma} [GeV]", "d#sigma/d#it{p}_{T}, (1/#it{T}_{AA}) (1/N_{evt}) dN/d#it{p}_{T} [mb GeV^{-1}]");
    TLegend * lg = new TLegend(0.60, 0.62, 0.94, 0.90);
    lg->SetBorderSize(0), lg->SetFillStyle(0), lg->SetTextSize(0.033);
    if (pps) boxes(pps, kBlack);
    if (pp) style(pp, kBlack, 24), pp->Draw("P same"), lg->AddEntry(pp, "#it{p}+#it{p}", "p");
    for (int k = 0; k < centrality::nclass; k++) {
      if (!ga[k]) continue;
      boxes(gas[k], col[k]);
      style(ga[k], col[k], mk[k]), ga[k]->Draw("P same");
      lg->AddEntry(ga[k], "Au+Au " + centrality::label(k), "p");
    }
    lg->Draw();
    label("#sqrt{#it{s}_{NN}} = 200 GeV, isolated #gamma, |#eta| < 0.7");
  }
  c2->Print(pd + "/spectra_corrected.pdf");

  // ---- corrections ----
  TCanvas * c3 = canvas("c_corr", 1300, 600);
  c3->Divide(2, 1, 0.001, 0.001);
  c3->cd(1), pad(gPad);
  frame(12, 34, 0, 1.2, "cluster #it{p}_{T} [GeV]", "#varepsilon_{reco, ID, iso} #times migration", 0.05);
  TLegend * l3 = new TLegend(0.50, 0.17, 0.94, 0.45);
  l3->SetBorderSize(0), l3->SetFillStyle(0), l3->SetTextSize(0.035);
  auto drawH = [&](TH1 * h, int cc, int m, const TString & t, TLegend * lg) {
    if (!h) return;
    h = (TH1 *)h->Clone();
    for (int b = 1; b <= h->GetNbinsX(); b++)
      if (!std::isfinite(h->GetBinContent(b)) || h->GetBinContent(b) <= 0 || h->GetBinCenter(b) < 14) h->SetBinContent(b, -1), h->SetBinError(b, 0);
    h->SetLineColor(cc), h->SetMarkerColor(cc), h->SetMarkerStyle(m), h->SetLineWidth(2);
    h->Draw("E1 same");
    lg->AddEntry(h, t, "lp");
  };
  drawH((TH1 *)f->Get("eff_pp"), kBlack, 24, "#it{p}+#it{p} (incl. vertex)", l3);
  for (int k = 0; k < centrality::nclass; k++) drawH((TH1 *)f->Get("eff_auau" + centrality::suffix(k)), col[k], mk[k], "Au+Au " + centrality::label(k), l3);
  l3->Draw();
  label("simulation", "", 0.20, 0.87, 0.045);
  c3->cd(2), pad(gPad);
  frame(12, 34, 0.7, 1.05, "cluster #it{p}_{T} [GeV]", "photon-trigger efficiency", 0.05);
  TLegend * l4 = new TLegend(0.50, 0.17, 0.94, 0.45);
  l4->SetBorderSize(0), l4->SetFillStyle(0), l4->SetTextSize(0.035);
  drawH((TH1 *)f->Get("trig_pp"), kBlack, 24, "#it{p}+#it{p} Photon 4 GeV", l4);
  for (int k = 0; k < centrality::nclass; k++) drawH((TH1 *)f->Get("trig_auau" + centrality::suffix(k)), col[k], mk[k], "Au+Au Photon 12 GeV, " + centrality::label(k), l4);
  l4->Draw();
  label("data", "", 0.20, 0.87, 0.045);
  c3->Print(pd + "/corrections.pdf");

  // ---- purity per class ----
  TCanvas * c4 = canvas("c_pur");
  frame(10, 34, 0, 1.8, "cluster #it{p}_{T} [GeV]", "purity #it{P}_{A}");
  TLegend * l5 = new TLegend(0.18, 0.60, 0.95, 0.74);
  l5->SetNColumns(3);
  l5->SetBorderSize(0), l5->SetFillStyle(0), l5->SetTextSize(0.026);
  TFile * fpp = TFile::Open(hd + "/purity_pp.root"), * faa = TFile::Open(hd + "/purity_auau.root");
  if (fpp && !fpp->IsZombie()) {
    // smooth purity (puritymaker.C smooth mode): Pade [1/1] fit with its 68% CI band, erf alternative dashed
    if (auto * b = getg(fpp, "purity_fit_band")) {
      b->SetFillColorAlpha(kGray + 1, 0.35), b->SetLineColor(kGray + 1), b->Draw("2 same");
      l5->AddEntry(b, "#it{p}+#it{p} Pad#acute{e} fit, 68% CI", "f");
    }
    if (auto * fp = (TF1 *)fpp->Get("purity_fit")) { fp->SetLineColor(kBlack), fp->SetLineWidth(2), fp->SetRange(10, 32), fp->Draw("same"); }
    if (auto * fe = (TF1 *)fpp->Get("purity_fit_erf")) {
      fe->SetLineColor(kBlack), fe->SetLineStyle(2), fe->SetLineWidth(1), fe->SetRange(10, 32), fe->Draw("same");
      l5->AddEntry(fe, "#it{p}+#it{p} erf fit (alt.)", "l");
    }
    if (auto * g = getg(fpp, "combined")) { for (int i = g->GetN() - 1; i >= 0; i--) if (g->GetPointY(i) <= 0) g->RemovePoint(i); style(g, kBlack, 24), g->Draw("P same"), l5->AddEntry(g, "#it{p}+#it{p}", "p"); }
  }
  if (faa && !faa->IsZombie()) {
    for (int k = 0; k < 4; k++) {
      auto * g = getg(faa, "combined" + centrality::suffix(k));
      if (!g) continue;
      for (int i = g->GetN() - 1; i >= 0; i--) if (g->GetPointY(i) <= 0) g->RemovePoint(i);
      for (int i = 0; i < g->GetN(); i++) g->SetPointX(i, g->GetPointX(i) + 0.3 * (k - 1.5));  // offset for visibility
      style(g, col[k], mk[k]), g->Draw("P same");
      l5->AddEntry(g, "Au+Au " + centrality::label(k), "p");
    }
  }
  l5->Draw();
  label("isolated, tight (region A)", "bootstrap median, 16-84% (stat.)");
  c4->Print(pd + "/purity_classes.pdf");
  printf("draw_raa: wrote raa_classes.pdf, raa_0_80.pdf, rcp.pdf, spectra_corrected.pdf, corrections.pdf, purity_classes.pdf in %s\n", pd.Data());
}
