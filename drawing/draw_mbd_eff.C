// draw_mbd_eff.C: drawing only. Reads hists/mbdeff_pp.root (macros/mbd_eff_pp.C) and writes drawing/pdfs/mbd_eff_pp.pdf:
//   page 1  P(MBD vertex | photon-triggered event) vs leading cluster pT for several NPB cuts, with PYTHIA
//   page 2  P(MBD N&S >= 1 live | photon-triggered event), same cuts
//   page 3  the ratios vs NPB cut, one curve per pT bin (plateau check)
//   page 4  leading-cluster NPB score with and without a vertex (shape-normalized above 0.9), per pT bin
// Usage: root -b -q draw_mbd_eff.C

namespace dme {
void pad(TVirtualPad * p) { p->SetLeftMargin(0.15), p->SetRightMargin(0.04), p->SetTopMargin(0.07), p->SetBottomMargin(0.13); }
TH1 * frame(double x0, double x1, double y0, double y1, const char * xt, const char * yt) {
  TH1 * h = gPad->DrawFrame(x0, y0, x1, y1);
  h->GetXaxis()->SetTitle(xt), h->GetYaxis()->SetTitle(yt);
  h->GetXaxis()->SetTitleSize(0.05), h->GetYaxis()->SetTitleSize(0.05), h->GetXaxis()->SetLabelSize(0.043), h->GetYaxis()->SetLabelSize(0.043);
  h->GetYaxis()->SetTitleOffset(1.3);
  return h;
}
void label(const char * l2, const char * l3 = "", double x = 0.19, double y = 0.86) {
  TLatex l;
  l.SetNDC(), l.SetTextSize(0.038);
  l.DrawLatex(x, y, "#bf{#it{sPHENIX}} Internal");
  l.DrawLatex(x, y - 0.05, l2);
  if (TString(l3) != "") l.DrawLatex(x, y - 0.10, l3);
}
void sanitize(TGraphAsymmErrors * g) {
  for (int i = g->GetN() - 1; i >= 0; i--)
    if (!std::isfinite(g->GetPointY(i)) || !std::isfinite(g->GetErrorYlow(i)) || !std::isfinite(g->GetErrorYhigh(i))) g->RemovePoint(i);
}
}  // namespace dme

void draw_mbd_eff() {
  using namespace dme;
  const TString base = gSystem->DirName(gSystem->DirName(gSystem->GetFromPipe("readlink -f " + TString(__FILE__))));
  const TString pdf = base + "/drawing/pdfs/mbd_eff_pp.pdf";
  gSystem->mkdir(base + "/drawing/pdfs", true);
  gStyle->SetOptStat(0), gStyle->SetOptTitle(0), gStyle->SetEndErrorSize(0);
  TFile * f = TFile::Open(base + "/hists/mbdeff_pp.root");
  if (!f || f->IsZombie()) { printf("draw_mbd_eff: missing hists/mbdeff_pp.root (run macros/mbd_eff_pp.C)\n"); return; }
  const int cuts[5] = {0, 1, 3, 5, 7};  // none, >0.5, >0.8, >0.95, >0.99
  const char * cutLab[8] = {"no NPB cut", "NPB > 0.5", "NPB > 0.7", "NPB > 0.8", "NPB > 0.9", "NPB > 0.95", "NPB > 0.98", "NPB > 0.99"};
  const int col[5] = {kGray + 2, kAzure + 2, kGreen + 2, kOrange + 7, kRed + 1};
  const int mk[5] = {24, 20, 21, 33, 34};
  TCanvas * c = new TCanvas("c", "c", 800, 650);
  pad(c);
  c->Print(pdf + "[");

  for (int page = 0; page < 2; page++) {
    c->Clear(), pad(c);
    frame(14, 32, 0, 1.15, "leading cluster #it{p}_{T} [GeV]",
          page == 0 ? "P(MBD vertex | Photon 4 GeV)" : "P(MBD N&S #geq 1 | Photon 4 GeV)");
    TLegend * lg = new TLegend(0.58, 0.16, 0.94, 0.46);
    lg->SetBorderSize(0), lg->SetFillStyle(0), lg->SetTextSize(0.035);
    for (int i = 0; i < 5; i++) {
      auto * g = (TGraphAsymmErrors *)f->Get(Form(page == 0 ? "eff_vtx_npb%d" : "eff_mbd_npb%d", cuts[i]));
      if (!g) continue;
      g = (TGraphAsymmErrors *)g->Clone();
      sanitize(g);
      for (int j = 0; j < g->GetN(); j++) g->SetPointX(j, g->GetPointX(j) + 0.15 * (i - 2)), g->SetPointEXlow(j, 0), g->SetPointEXhigh(j, 0);
      g->SetMarkerStyle(mk[i]), g->SetMarkerColor(col[i]), g->SetLineColor(col[i]), g->SetMarkerSize(1.1);
      g->Draw("P same");
      lg->AddEntry(g, Form("data, %s", cutLab[cuts[i]]), "p");
    }
    if (page == 0)
      if (auto * gs = (TGraphAsymmErrors *)f->Get("sim_vtx")) {
        gs = (TGraphAsymmErrors *)gs->Clone();
        sanitize(gs);
        gs->SetFillColorAlpha(kBlack, 0.25), gs->SetLineColor(kBlack), gs->SetMarkerStyle(1);
        gs->Draw("2 same");
        lg->AddEntry(gs, "PYTHIA, vs truth #gamma #it{p}_{T}", "f");
      }
    lg->Draw();
    label("#it{p}+#it{p} #sqrt{#it{s}} = 200 GeV, bit 30 (no MBD req.)", "leading cluster |#eta| < 0.7");
    c->Print(pdf);
  }

  // page 3: vs NPB cut, one curve per pT bin
  TH2 * hden = (TH2 *)f->Get("hden"), * hvtx = (TH2 *)f->Get("hnum_vtx");
  if (hden && hvtx) {
    c->Clear(), pad(c);
    const int nc = hden->GetNbinsY();
    frame(-0.5, nc - 0.5, 0, 1.15, "NPB cut", "P(MBD vertex | Photon 4 GeV)")->GetXaxis()->SetNdivisions(nc, false);
    TLegend * lg = new TLegend(0.60, 0.16, 0.94, 0.50);
    lg->SetBorderSize(0), lg->SetFillStyle(0), lg->SetTextSize(0.032);
    const int pc[8] = {kRed + 1, kOrange + 7, kGreen + 2, kTeal + 2, kAzure + 2, kBlue + 2, kViolet + 1, kGray + 2};
    for (int b = 1; b <= hden->GetNbinsX(); b++) {
      TGraphAsymmErrors * g = new TGraphAsymmErrors();
      for (int k = 1; k <= nc; k++) {
        const double d = hden->GetBinContent(b, k), n = hvtx->GetBinContent(b, k);
        if (d <= 0) continue;
        const double e = n / d, lo = TEfficiency::ClopperPearson(d, n, 0.682689, false), hi = TEfficiency::ClopperPearson(d, n, 0.682689, true);
        const int j = g->GetN();
        g->SetPoint(j, k - 1 + 0.04 * (b - 4.5), e), g->SetPointError(j, 0, 0, e - lo, hi - e);
      }
      g->SetMarkerStyle(20), g->SetMarkerSize(0.9), g->SetMarkerColor(pc[(b - 1) % 8]), g->SetLineColor(pc[(b - 1) % 8]);
      g->Draw("PL same");
      lg->AddEntry(g, Form("%.0f-%.0f GeV", hden->GetXaxis()->GetBinLowEdge(b), hden->GetXaxis()->GetBinUpEdge(b)), "lp");
    }
    lg->Draw();
    TLatex t;
    t.SetTextSize(0.026);
    for (int k = 0; k < nc; k++) t.DrawLatex(k - 0.3, 1.08, k == 0 ? "none" : Form(">%s", TString(cutLab[k]).ReplaceAll("NPB > ", "").Data()));
    label("#it{p}+#it{p}, bit 30: plateau check", "", 0.19, 0.30);
    c->Print(pdf);
  }

  // page 4: NPB score shapes
  TH2 * nV = (TH2 *)f->Get("hnpb_vtx"), * nN = (TH2 *)f->Get("hnpb_novtx");
  if (nV && nN) {
    c->Clear();
    c->Divide(4, 2, 0.001, 0.001);
    for (int b = 1; b <= std::min(8, nV->GetNbinsX()); b++) {
      c->cd(b), gPad->SetLogy(), gPad->SetLeftMargin(0.14), gPad->SetRightMargin(0.03), gPad->SetTopMargin(0.08), gPad->SetBottomMargin(0.13);
      TH1 * a = nV->ProjectionY(Form("pv%d", b), b, b), * o = nN->ProjectionY(Form("pn%d", b), b, b);
      const int k9 = a->FindBin(0.9001);
      const double ia = a->Integral(k9, a->GetNbinsX()), io = o->Integral(k9, o->GetNbinsX());
      if (ia > 0) a->Scale(1. / ia);
      if (io > 0) o->Scale(1. / io);
      a->SetLineColor(kAzure + 2), o->SetLineColor(kRed + 1), a->SetLineWidth(2), o->SetLineWidth(2);
      a->GetXaxis()->SetTitle("NPB score"), a->GetXaxis()->SetTitleSize(0.06), a->GetXaxis()->SetLabelSize(0.05), a->GetYaxis()->SetLabelSize(0.05);
      a->SetMinimum(1e-3), a->SetMaximum(std::max(a->GetMaximum(), o->GetMaximum()) * 5);
      a->Draw("hist"), o->Draw("hist same");
      TLatex t;
      t.SetNDC(), t.SetTextSize(0.065);
      t.DrawLatex(0.18, 0.84, Form("%.0f-%.0f GeV", nV->GetXaxis()->GetBinLowEdge(b), nV->GetXaxis()->GetBinUpEdge(b)));
      if (b == 1) { t.SetTextColor(kAzure + 2), t.DrawLatex(0.18, 0.76, "vertex"); t.SetTextColor(kRed + 1), t.DrawLatex(0.18, 0.68, "no vertex"); }
    }
    c->Print(pdf);
  }
  c->Print(pdf + "]");
  printf("draw_mbd_eff: wrote %s\n", pdf.Data());
}
