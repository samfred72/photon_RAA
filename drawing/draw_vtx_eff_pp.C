// draw_vtx_eff_pp.C: drawing only. Reads hists/vtxeff_pp.root (macros/vtx_eff_pp.C); writes drawing/pdfs/vtx_eff_pp.pdf:
//   page 1  MBD-vertex efficiency vs truth photon pT: nominal (stat. bars, sys. boxes), per period, unweighted variants
//   page 2  reco z closure per period: data vs reweighted and unweighted mixed SI+DI PYTHIA (unit area in |z| < 60)
//   page 3  truth-vertex weight w(z) per period
// Usage: root -b -q draw_vtx_eff_pp.C

namespace dve {
void pad(TVirtualPad * p) { p->SetLeftMargin(0.15), p->SetRightMargin(0.04), p->SetTopMargin(0.07), p->SetBottomMargin(0.13); }
TH1 * frame(double x0, double x1, double y0, double y1, const char * xt, const char * yt) {
  TH1 * h = gPad->DrawFrame(x0, y0, x1, y1);
  h->GetXaxis()->SetTitle(xt), h->GetYaxis()->SetTitle(yt);
  h->GetXaxis()->SetTitleSize(0.05), h->GetYaxis()->SetTitleSize(0.05), h->GetXaxis()->SetLabelSize(0.043), h->GetYaxis()->SetLabelSize(0.043);
  h->GetYaxis()->SetTitleOffset(1.35);
  return h;
}
void label(double x, double y, std::vector<TString> lines, double size = 0.036) {
  TLatex l;
  l.SetNDC(), l.SetTextSize(size);
  l.DrawLatex(x, y, "#bf{#it{sPHENIX}} Internal");
  for (size_t i = 0; i < lines.size(); i++) l.DrawLatex(x, y - 0.05 * (i + 1), lines[i]);
}
void sanitize(TH1 * h) {
  for (int b = 0; b <= h->GetNbinsX() + 1; b++)
    if (!std::isfinite(h->GetBinContent(b)) || !std::isfinite(h->GetBinError(b))) h->SetBinContent(b, 0), h->SetBinError(b, 0);
}
// points (bins with content > 0) of h, x offset dx, no x errors
TGraphAsymmErrors * pts(TH1 * h, double dx, bool errors = true) {
  TGraphAsymmErrors * g = new TGraphAsymmErrors();
  for (int b = 1; b <= h->GetNbinsX(); b++) {
    if (!(h->GetBinContent(b) > 0)) continue;
    const int j = g->GetN();
    g->SetPoint(j, h->GetBinCenter(b) + dx, h->GetBinContent(b));
    const double e = errors ? h->GetBinError(b) : 0;
    g->SetPointError(j, 0, 0, e, e);
  }
  return g;
}
}  // namespace dve

void draw_vtx_eff_pp() {
  using namespace dve;
  const TString base = gSystem->DirName(gSystem->DirName(gSystem->GetFromPipe("readlink -f " + TString(__FILE__))));
  const TString pdf = base + "/drawing/pdfs/vtx_eff_pp.pdf";
  gSystem->mkdir(base + "/drawing/pdfs", true);
  gStyle->SetOptStat(0), gStyle->SetOptTitle(0), gStyle->SetEndErrorSize(0);
  TFile * f = TFile::Open(base + "/hists/vtxeff_pp.root");
  if (!f || f->IsZombie()) { printf("draw_vtx_eff_pp: missing hists/vtxeff_pp.root (run macros/vtx_eff_pp.C)\n"); return; }
  auto H = [&](const char * n) { TH1 * h = (TH1 *)f->Get(n); if (h) { h = (TH1 *)h->Clone(); sanitize(h); } return h; };
  auto par = [&](const char * n) { auto * p = (TParameter<double> *)f->Get(n); return p ? p->GetVal() : NAN; };
  TCanvas * c = new TCanvas("c", "c", 800, 650);
  c->Print(pdf + "[");

  // ---- page 1: efficiency ----
  c->Clear(), pad(c);
  frame(10, 32, 0, 1.25, "truth photon #it{p}_{T} [GeV]", "#varepsilon_{vtx} = P(MBD vertex, |#it{z}_{reco}| < 60 cm)");
  TLegend * lg = new TLegend(0.17, 0.15, 0.80, 0.42);
  lg->SetBorderSize(0), lg->SetFillStyle(0), lg->SetTextSize(0.032);
  TH1 * nom = H("eps_vtx"), * st = H("eps_vtx_stat");
  if (nom && st) {
    TGraphAsymmErrors * box = new TGraphAsymmErrors();
    for (int b = 1; b <= nom->GetNbinsX(); b++) {
      if (!(nom->GetBinContent(b) > 0)) continue;
      const double sys = sqrt(std::max(0., pow(nom->GetBinError(b), 2) - pow(st->GetBinError(b), 2)));
      const int j = box->GetN();
      box->SetPoint(j, nom->GetBinCenter(b), nom->GetBinContent(b)), box->SetPointError(j, 0.4, 0.4, sys, sys);
    }
    box->SetFillColorAlpha(kRed + 1, 0.3), box->SetLineColor(kRed + 1), box->Draw("2 same");
    TGraphAsymmErrors * g = pts(st, 0);
    g->SetMarkerStyle(20), g->SetMarkerColor(kRed + 1), g->SetLineColor(kRed + 1), g->SetMarkerSize(1.2), g->Draw("P same");
    lg->AddEntry(g, "nominal: reweighted, #it{L}-weighted periods (box: sys.)", "p");
  }
  const char * other[4] = {"eps_vtx_p0", "eps_vtx_p1", "eps_vtx_unw60", "eps_vtx_unwany"};
  const char * olab[4] = {"0 mrad (reweighted)", "1.5 mrad (reweighted)", "unweighted PYTHIA, |#it{z}_{reco}| < 60 cm",
                          "unweighted PYTHIA, any vertex (old #varepsilon_{vtx})"};
  const int ocol[4] = {kAzure + 2, kGreen + 2, kGray + 2, kBlack};
  const int omk[4] = {24, 25, 27, 32};
  for (int i = 0; i < 4; i++) {
    TH1 * h = H(other[i]);
    if (!h) continue;
    TGraphAsymmErrors * g = pts(h, 0.25 * (i + 1) - 0.6, i < 2);
    g->SetMarkerStyle(omk[i]), g->SetMarkerColor(ocol[i]), g->SetLineColor(ocol[i]), g->SetMarkerSize(1.1), g->Draw("P same");
    lg->AddEntry(g, olab[i], "p");
  }
  lg->Draw();
  label(0.19, 0.86, {"#it{p}+#it{p} #sqrt{#it{s}} = 200 GeV, PYTHIA SI+DI", "isolated truth #gamma, |#eta| < 0.7, all-#it{z} denominator"});
  c->Print(pdf);

  // ---- page 2: reco z closure ----
  c->Clear();
  c->Divide(2, 1, 0.001, 0.001);
  for (int p = 0; p < 2; p++) {
    c->cd(p + 1), pad(gPad), gPad->SetLeftMargin(0.17);
    TH1 * d = H(Form("hz_data_p%d", p)), * m = H(Form("hz_mc_p%d", p)), * m0 = H(Form("hz_mc0_p%d", p));
    if (!d || !m || !m0) continue;
    double ymax = 0;
    for (TH1 * h : {d, m, m0}) ymax = std::max(ymax, h->GetMaximum());
    frame(-80, 80, 0, 1.5 * ymax, "#it{z}_{reco} [cm]", "fraction per 5 cm");
    m0->SetLineColor(kGray + 2), m0->SetLineStyle(2), m0->SetLineWidth(2), m0->Draw("hist same");
    m->SetLineColor(kRed + 1), m->SetLineWidth(2), m->Draw("hist same");
    d->SetMarkerStyle(20), d->SetMarkerSize(0.8), d->SetMarkerColor(kBlack), d->SetLineColor(kBlack), d->Draw("E1 same");
    TLegend * l2 = new TLegend(0.19, 0.62, 0.95, 0.78);
    l2->SetBorderSize(0), l2->SetFillStyle(0), l2->SetTextSize(0.04);
    l2->AddEntry(d, "data", "p"), l2->AddEntry(m, "PYTHIA reweighted", "l"), l2->AddEntry(m0, "PYTHIA unweighted", "l");
    l2->Draw();
    label(0.19, 0.88, {Form("%s, #it{L} = %.1f pb^{-1}, #it{f}_{d} = %.3f", p == 0 ? "0 mrad" : "1.5 mrad", par(Form("L_p%d", p)), par(Form("fd_p%d", p)))}, 0.04);
  }
  c->Print(pdf);

  // ---- page 3: weights ----
  c->Clear(), pad(c), c->SetLogy();
  TH1 * w0 = H("w_z_p0"), * w1 = H("w_z_p1");
  if (w0 && w1) {
    frame(-200, 200, 1e-3, 30, "#it{z}_{truth} [cm]", "truth-vertex weight w(#it{z})");
    w0->SetLineColor(kAzure + 2), w0->SetLineWidth(2), w0->Draw("hist same");
    w1->SetLineColor(kGreen + 2), w1->SetLineWidth(2), w1->Draw("hist same");
    TLegend * l3 = new TLegend(0.52, 0.16, 0.94, 0.28);
    l3->SetBorderSize(0), l3->SetFillStyle(0), l3->SetTextSize(0.032), l3->SetFillColor(kWhite), l3->SetFillStyle(1001);
    l3->AddEntry(w0, Form("0 mrad (seed #sigma = %.1f cm)", par("sigma_data_p0")), "l");
    l3->AddEntry(w1, Form("1.5 mrad (seed #sigma = %.1f cm)", par("sigma_data_p1")), "l");
    l3->Draw();
    TLine ln;
    ln.SetLineStyle(3);
    for (double z : {-60., 60.}) ln.DrawLine(z, 1e-3, z, 30);
    label(0.19, 0.86, {Form("PYTHIA generated #sigma_{z} = %.1f cm", par("sigma_gen")), "dotted: closure window |#it{z}_{reco}| < 60 cm"});
  }
  c->Print(pdf);
  c->SetLogy(0);
  c->Print(pdf + "]");
  printf("draw_vtx_eff_pp: wrote %s\n", pdf.Data());
}
