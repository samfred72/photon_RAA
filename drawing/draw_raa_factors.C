// draw_raa_factors.C: drawing only. Every factor of R_AA (compute_raa.C), one page each, into drawing/pdfs/raa_factors.pdf:
//   R_AA(c,b) = [S_AA/(N_evt*eps_sel*eps_trig,AA*eps_AA)] / (T_AA * S_pp*(1-f_bkg)/(L_eff*eps_trig,pp*eps_pp*eps_vtx))
//   S = P_A * N_A / dpT.
// Reads hists/raa.root, purity_{auau,pp}.root, {auau,pp}_data_hists.root, norm_{auau,pp}.root.
// Pages: 1 N_A; 2 P_A; 3 S; 4 eps (reco/ID/iso); 5 eps_trig; 6 p+p eps_vtx and f_bkg; 7 N_evt, eps_sel, T_AA vs
// centrality; 8 global constants; 9 Y_AA and sigma_pp; 10 R_AA.
// Usage: root -b -q draw_raa_factors.C
#include "../macros/centrality.h"

namespace drf {
const int col[5] = {kRed + 1, kOrange + 7, kGreen + 2, kAzure + 2, kViolet + 1};
const int mk[5] = {20, 21, 33, 34, 29};
void margins(TVirtualPad * p, bool logy = false) {
  p->SetLeftMargin(0.15), p->SetRightMargin(0.04), p->SetTopMargin(0.07), p->SetBottomMargin(0.13);
  p->SetLogy(logy);
}
TH1 * frame(double x0, double x1, double y0, double y1, const char * xt, const char * yt) {
  TH1 * h = gPad->DrawFrame(x0, y0, x1, y1);
  h->GetXaxis()->SetTitle(xt), h->GetYaxis()->SetTitle(yt);
  h->GetXaxis()->SetTitleSize(0.05), h->GetYaxis()->SetTitleSize(0.05), h->GetXaxis()->SetLabelSize(0.043), h->GetYaxis()->SetLabelSize(0.043);
  h->GetYaxis()->SetTitleOffset(1.35);
  return h;
}
void header(const char * l2, const char * l3 = "", double x = 0.19, double y = 0.86) {
  TLatex l;
  l.SetNDC(), l.SetTextSize(0.036);
  l.DrawLatex(x, y, "#bf{#it{sPHENIX}} Internal");
  l.DrawLatex(x, y - 0.048, l2);
  // l3 may hold several lines separated by ";;"
  TObjArray * parts = TString(l3).Tokenize(";;");
  for (int i = 0; i < parts->GetEntries(); i++) l.DrawLatex(x, y - 0.048 * (i + 2), ((TObjString *)parts->At(i))->GetString());
  delete parts;
}
// finite, positive-only copy of a histogram as a graph (x shifted by dx), within [x0, x1]
TGraphErrors * hgraph(TH1 * h, double dx, double x0, double x1) {
  TGraphErrors * g = new TGraphErrors();
  if (!h) return g;
  for (int b = 1; b <= h->GetNbinsX(); b++) {
    const double x = h->GetBinCenter(b), y = h->GetBinContent(b), e = h->GetBinError(b);
    if (x < x0 || x > x1 || !std::isfinite(y) || !std::isfinite(e) || y <= 0) continue;
    const int n = g->GetN();
    g->SetPoint(n, x + dx, y), g->SetPointError(n, 0, e);
  }
  return g;
}
TGraphAsymmErrors * gclean(TGraphAsymmErrors * g0, double dx, double x0, double x1, double scale = 1) {
  TGraphAsymmErrors * g = new TGraphAsymmErrors();
  if (!g0) return g;
  for (int i = 0; i < g0->GetN(); i++) {
    const double x = g0->GetPointX(i), y = g0->GetPointY(i) * scale, el = g0->GetErrorYlow(i) * scale, eh = g0->GetErrorYhigh(i) * scale;
    if (x < x0 || x > x1 || !std::isfinite(y) || !std::isfinite(el) || !std::isfinite(eh) || y <= 0) continue;
    const int n = g->GetN();
    g->SetPoint(n, x + dx, y), g->SetPointError(n, 0, 0, std::min(el, 0.999 * y), eh);
  }
  return g;
}
template <class G> void style(G * g, int c, int m) { g->SetMarkerColor(c), g->SetLineColor(c), g->SetMarkerStyle(m), g->SetMarkerSize(1.1), g->SetLineWidth(2); }
double par(TFile * f, const char * n) { auto * p = f ? (TParameter<double> *)f->Get(n) : nullptr; return p ? p->GetVal() : NAN; }
TLegend * legend(double x0, double y0, double x1, double y1) {
  TLegend * l = new TLegend(x0, y0, x1, y1);
  l->SetBorderSize(0), l->SetFillStyle(0), l->SetTextSize(0.035);
  return l;
}
}  // namespace drf

void draw_raa_factors() {
  using namespace drf;
  const TString base = gSystem->DirName(gSystem->DirName(gSystem->GetFromPipe("readlink -f " + TString(__FILE__))));
  const TString hd = base + "/hists", pdf = base + "/drawing/pdfs/raa_factors.pdf";
  gSystem->mkdir(base + "/drawing/pdfs", true);
  gStyle->SetOptStat(0), gStyle->SetOptTitle(0), gStyle->SetEndErrorSize(0);
  TFile * fR = TFile::Open(hd + "/raa.root"), * fPA = TFile::Open(hd + "/purity_auau.root"), * fPP = TFile::Open(hd + "/purity_pp.root");
  TFile * fDA = TFile::Open(hd + "/auau_data_hists.root"), * fDP = TFile::Open(hd + "/pp_data_hists.root");
  TFile * fNA = TFile::Open(hd + "/norm_auau.root"), * fNP = TFile::Open(hd + "/norm_pp.root");
  for (TFile * f : {fR, fPA, fPP, fDA, fDP, fNA, fNP}) if (!f || f->IsZombie()) { printf("draw_raa_factors: missing input in %s\n", hd.Data()); return; }
  const int nc = centrality::nclass;
  const double x0 = 9, x1 = 33;
  TCanvas * c = new TCanvas("c", "c", 800, 650);
  c->Print(pdf + "[");
  auto dxk = [](int k) { return 0.18 * (k - 2.5); };

  // generic pT page: Au+Au per class from fA(k), p+p from fP
  auto ptPage = [&](const char * yt, double y0, double y1, bool logy, std::function<TObject *(int)> fA, TObject * oP, const char * l2, const char * l3,
                    double lx0 = 0.62, double ly0 = 0.60, bool perBinWidth = false, double yline = NAN) {
    c->Clear(), margins(c, logy);
    frame(x0, x1, y0, y1, "cluster #it{p}_{T} [GeV]", yt);
    if (std::isfinite(yline)) { TLine l(x0, yline, x1, yline); l.SetLineStyle(2), l.SetLineColor(kGray + 2), l.SetLineWidth(2), l.DrawClone(); }
    TLegend * lg = legend(lx0, ly0, lx0 + 0.32, ly0 + 0.30);
    auto drawObj = [&](TObject * o, double dx, int cl, int m, const TString & lab) {
      if (!o) return;
      TGraph * g = nullptr;
      if (o->InheritsFrom(TH1::Class())) {
        TH1 * h = (TH1 *)o->Clone();
        if (perBinWidth) h->Scale(1, "width");
        g = hgraph(h, dx, x0, x1);
      } else g = gclean((TGraphAsymmErrors *)o, dx, x0, x1);
      if (g->GetN() == 0) return;
      style(g, cl, m), g->Draw("P same"), lg->AddEntry(g, lab, "p");
    };
    for (int k = 0; k < nc; k++) drawObj(fA ? fA(k) : nullptr, dxk(k), col[k], mk[k], "Au+Au " + centrality::label(k));
    drawObj(oP, 0.55, kBlack, 24, "#it{p}+#it{p}");
    lg->Draw();
    header(l2, l3);
    c->Print(pdf);
  };

  // 1 N_A
  ptPage("#it{N}_{A} / #Delta#it{p}_{T} [GeV^{-1}]", 0.3, 3e5, true, [&](int k) { return fDA->Get(Form("hpt0_c%d", k)); }, fDP->Get("hpt0"),
         "region-A clusters (tight, isolated, NPB > 0.5), |#it{z}_{vtx}| < 10 cm", "raw counts per GeV (stat. error)", 0.20, 0.16, true);
  // 2 P_A
  ptPage("purity #it{P}_{A}", 0, 1.3, false, [&](int k) { return fPA->Get(Form("combined_c%d", k)); }, fPP->Get("combined"),
         "ABCD purity of region A (bootstrap median, 16-84%)", "", 0.62, 0.16);
  // 3 S
  ptPage("#it{S} = #it{P}_{A} #it{N}_{A} / #Delta#it{p}_{T} [GeV^{-1}]", 0.3, 3e5, true, [&](int k) { return fPA->Get(Form("signal_c%d", k)); },
         fPP->Get("signal"), "photon signal in region A", "", 0.20, 0.16);
  // 4 eps
  ptPage("#varepsilon (reco, ID, iso, NPB, migration)", 0, 1.5, false, [&](int k) { return fR->Get(Form("eff_auau_c%d", k)); }, fR->Get("eff_pp"),
         "bin-by-bin efficiency (PYTHIA)", "", 0.62, 0.62);
  // 5 eps_trig
  ptPage("#varepsilon_{trig}", 0.5, 1.15, false, [&](int k) { return fR->Get(Form("trig_auau_c%d", k)); }, fR->Get("trig_pp"),
         "photon-trigger efficiency (Au+Au bit 23, #it{p}+#it{p} bit 30)", "", 0.62, 0.16);

  // 6 p+p eps_vtx, 1 - f_bkg
  {
    c->Clear(), margins(c);
    frame(x0, x1, 0, 1.3, "cluster #it{p}_{T} [GeV]", "#it{p}+#it{p} factor");
    TLegend * lg = legend(0.45, 0.16, 0.94, 0.36);
    TH1 * hv = (TH1 *)fR->Get("eps_vtx_pp"), * hf = (TH1 *)fR->Get("f_bkg_pp");
    if (hv) { auto * g = hgraph(hv, 0, x0, x1); style(g, kBlack, 20), g->Draw("P same"), lg->AddEntry(g, "#varepsilon_{vtx}: P(vertex | #gamma event), PYTHIA", "p"); }
    if (hf) {
      TGraphErrors * g = new TGraphErrors();
      for (int b = 1; b <= hf->GetNbinsX(); b++) {
        const double x = hf->GetBinCenter(b), y = hf->GetBinContent(b), e = hf->GetBinError(b);
        if (x < x0 || x > x1 || !std::isfinite(y) || !std::isfinite(e)) continue;
        const int n = g->GetN();
        g->SetPoint(n, x + 0.2, 1 - y), g->SetPointError(n, 0, e);
      }
      style(g, kRed + 1, 25), g->Draw("P same"), lg->AddEntry(g, "1 #minus #it{f}_{bkg}: collision fraction of region A (NPB fit)", "p");
    }
    lg->Draw();
    header("#it{p}+#it{p} only", "#sigma_{pp} #propto (1 #minus #it{f}_{bkg}) / #varepsilon_{vtx}");
    c->Print(pdf);
  }

  // 7 vs centrality: N_evt, eps_sel, T_AA
  {
    c->Clear();
    c->SetLogy(0);
    c->Divide(2, 2, 0.002, 0.002);
    const char * yt[3] = {"#it{N}_{evt}", "#varepsilon_{sel}", "#LT#it{T}_{AA}#GT [mb^{-1}]"};
    for (int q = 0; q < 3; q++) {
      c->cd(q + 1);
      gPad->SetLeftMargin(0.18), gPad->SetRightMargin(0.04), gPad->SetTopMargin(0.08), gPad->SetBottomMargin(0.12);
      gPad->SetLogy(q != 1);
      TH1D * h = new TH1D(Form("hcent%d", q), "", nc, 0, nc);
      for (int k = 0; k < nc; k++) {
        h->GetXaxis()->SetBinLabel(k + 1, centrality::label(k));
        const double v = par(fR, Form(q == 0 ? "nevt_c%d" : q == 1 ? "evsel_c%d" : "taa_c%d", k));
        h->SetBinContent(k + 1, std::isfinite(v) ? v : 0);
        h->SetBinError(k + 1, q == 2 ? par(fR, Form("taa_err_c%d", k)) : 0.);
      }
      h->GetYaxis()->SetTitle(yt[q]), h->GetYaxis()->SetTitleSize(0.055), h->GetYaxis()->SetLabelSize(0.045), h->GetXaxis()->SetLabelSize(0.06);
      h->GetYaxis()->SetTitleOffset(1.5);
      if (q == 1) h->SetMinimum(0.7), h->SetMaximum(1.0);
      else h->SetMinimum(h->GetMinimum(0) * 0.3), h->SetMaximum(h->GetMaximum() * 5);
      h->SetMarkerStyle(20), h->SetMarkerColor(kBlack), h->SetLineColor(kBlack);
      h->Draw("P E1");
      TLatex t;
      t.SetTextSize(0.045), t.SetTextAlign(21);
      for (int k = 0; k < nc; k++)
        t.DrawLatex(k + 0.5, q == 1 ? h->GetBinContent(k + 1) + 0.012 : h->GetBinContent(k + 1) * 1.6,
                    q == 0 ? Form("%.3g", h->GetBinContent(k + 1)) : Form("%.3f", h->GetBinContent(k + 1)));
      TLatex l;
      l.SetNDC(), l.SetTextSize(0.05);
      l.DrawLatex(0.24, 0.86, q == 0 ? "N_{MB} F10 w_{c} / C" : q == 1 ? "run 76546 table, class avg." : "Glauber, #sigma_{NN} = 42 mb");
    }
    c->cd(4);
    TLatex n;
    n.SetNDC(), n.SetTextSize(0.055);
    n.DrawLatex(0.08, 0.80, "Constant in #it{p}_{T}, per class:");
    n.DrawLatex(0.08, 0.68, "Y_{AA} #propto 1 / (N_{evt} #varepsilon_{sel})");
    n.DrawLatex(0.08, 0.56, "R_{AA} #propto 1 / #LT#it{T}_{AA}#GT");
    n.DrawLatex(0.08, 0.40, "#varepsilon_{sel}: fraction of bit-14 events");
    n.DrawLatex(0.08, 0.32, "  that get a centrality (run 76546)");
    c->Print(pdf);
    c->Clear();
    c->cd();
  }

  // 8 constants
  {
    c->Clear();
    TLatex t;
    t.SetNDC(), t.SetTextSize(0.033);
    double y = 0.92;
    auto line = [&](const TString & s) { t.DrawLatex(0.08, y, s), y -= 0.052; };
    line("#bf{Global constants of R_{AA} (compute_raa.C)}");
    line(Form("Au+Au  N_{MB} = #Sigma_{runs} L_{14} S_{23}/L_{23} = %.4g   (photon-sampled bit-14 events)", par(fNA, "N_MB_total")));
    line(Form("Au+Au  F10 = %.4f   (fraction of photon-sample events with |z| < 10 cm)", par(fNA, "F10_ph")));
    line(Form("Au+Au  coverage C = %.2f%%   (bit-14 percentile range, run-76546 table)", par(fR, "coverage_pct")));
    line(Form("Au+Au  N_{evt} scale vs. #varepsilon_{trig} = %.2f convention: %.4f", par(fNA, "eps_trig"), par(fR, "norm_scale")));
    line(Form("Au+Au  measured MB percentile range W = %.1f%%", par(fNA, "W_percent")));
    line(Form("p+p    L_{full} = %.2f pb^{-1}   (bit-30 scalers, #sigma_{MBD} = %.1f mb)", par(fNP, "L_full_invmb") * 1e-9, par(fNP, "sigma_MBD_mb")));
    line(Form("p+p    f_{z}^{data} = %.4f   (P(|z| < 60 cm | vertex); data has no vertex beyond 60 cm)", par(fNP, "f_z")));
    line(Form("p+p    L_{eff} = L_{full} f_{z}^{data} = %.2f pb^{-1}", par(fR, "L_eff_invmb") * 1e-9));
    line(Form("p+p    f_{z}^{sim} = %.4f   (divides the truth count in #varepsilon_{pp})", par(fR, "f_z_sim_pp")));
    line("Glauber  #sigma_{NN} = 42 mb, N_{part}-ordered (glau_auau_ntuple_nominal.root)");
    c->Print(pdf);
  }

  // 9 Y_AA and sigma_pp
  ptPage("(1/N_{evt}) dN/d#it{p}_{T} [GeV^{-1}]", 1e-11, 1e-4, true,
         [&](int k) { return fR->Get(Form("yield_auau_c%d", k)); }, nullptr, "corrected Au+Au per-event yields", "", 0.20, 0.16);
  {
    c->Clear(), margins(c, true);
    frame(x0, x1, 0.1, 3e3, "cluster #it{p}_{T} [GeV]", "d#sigma_{pp}/d#it{p}_{T} (|#eta| < 0.7) [pb GeV^{-1}]");
    auto * g = gclean((TGraphAsymmErrors *)fR->Get("xsec_pp"), 0, x0, x1, 1e9);
    style(g, kBlack, 24), g->Draw("P same");
    header("#it{p}+#it{p} cross section", "#it{S}_{pp}(1 #minus #it{f}_{bkg}) / (L_{eff} #varepsilon_{trig} #varepsilon_{pp} #varepsilon_{vtx})");
    c->Print(pdf);
  }
  // 10 R_AA
  ptPage("#it{R}_{AA}", 0, 2.0, false, [&](int k) { return fR->Get(Form("raa_c%d", k)); }, nullptr, "Au+Au #it{R}_{AA}, #sqrt{#it{s}_{NN}} = 200 GeV", "isolated #gamma, |#eta^{#gamma}| < 0.7;;|#it{z}_{vtx}| < 10 cm (Au+Au), 60 cm (#it{p}+#it{p})", 0.20, 0.16, false, 1.);
  c->Print(pdf + "]");
  printf("draw_raa_factors: wrote %s\n", pdf.Data());
}
