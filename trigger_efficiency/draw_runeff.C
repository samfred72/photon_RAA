// draw_runeff.C: drawing only. Reads output/runeff.root (runeff.C) and writes
//   pdfs/runeff_vz10.pdf     Photon 12 efficiency per run, 15-20 GeV, |vz| < 10 cm: leading photon-cluster ET (top)
//                            and highest EMCal cluster E (bottom); every run with a non-empty denominator is
//                            drawn; dashed line = efficiency from the counts summed over all runs
//   pdfs/hottower_runs.pdf   hot-tower clusters per 1000 clusters with E > 15 GeV, per run (tower1, tower2)
// Statistical errors only.  Usage: root -b -q draw_runeff.C

void draw_runeff() {
  const TString dir = gSystem->DirName(gSystem->GetFromPipe("readlink -f " + TString(__FILE__)));
  TFile *f = TFile::Open(dir + "/output/runeff.root");
  if (!f || f->IsZombie()) { printf("draw_runeff: no output/runeff.root (run runeff.C)\n"); return; }
  gSystem->mkdir(dir + "/pdfs", true);
  gStyle->SetOptStat(0); gStyle->SetOptTitle(0); gStyle->SetEndErrorSize(0);
  const double x0 = 67500, x1 = 79000;
  const double kMinDen = 1;  // show every run with a non-empty denominator

  auto frame = [&](double ylo, double yhi, const char *yt) {
    TH1F *fr = gPad->DrawFrame(x0, ylo, x1, yhi);
    fr->SetXTitle("run"); fr->SetYTitle(yt);
    fr->GetXaxis()->SetTitleSize(0.07); fr->GetYaxis()->SetTitleSize(0.07); fr->GetYaxis()->SetTitleOffset(0.55);
    fr->GetXaxis()->SetLabelSize(0.06); fr->GetYaxis()->SetLabelSize(0.06); fr->GetXaxis()->SetNdivisions(510);
    fr->GetXaxis()->SetNoExponent();
  };

  // (1) efficiency per run
  TCanvas *c = new TCanvas("c", "c", 1400, 900);
  c->Divide(1, 2, 0, 0);
  const char *vars[2] = {"lead_et", "max_e"};
  const char *vt[2] = {"leading photon-cluster #it{E}_{T}", "highest EMCal cluster #it{E}"};
  for (int v = 0; v < 2; v++) {
    c->cd(v + 1);
    gPad->SetLeftMargin(0.08); gPad->SetRightMargin(0.02); gPad->SetTopMargin(v == 0 ? 0.08 : 0.02); gPad->SetBottomMargin(v == 0 ? 0.02 : 0.14);
    frame(0.0, 1.35, "efficiency");
    auto *g = (TGraphAsymmErrors *)f->Get(Form("eff_photon12_%s_run", vars[v]));
    if (!g) continue;
    auto *gd = (TGraph *)f->Get(Form("den_photon12_%s_run", vars[v]));
    auto *tot = (TVectorD *)f->Get(Form("sum_photon12_%s", vars[v]));
    auto *gs = new TGraphAsymmErrors();
    int nShown = 0;
    for (int i = 0; i < g->GetN(); i++) {
      if (!gd || gd->GetY()[i] < kMinDen || !std::isfinite(g->GetY()[i])) continue;
      gs->SetPoint(nShown, g->GetX()[i], g->GetY()[i]);
      gs->SetPointError(nShown, 0, 0, g->GetErrorYlow(i), g->GetErrorYhigh(i));
      nShown++;
    }
    gs->SetMarkerStyle(20); gs->SetMarkerSize(0.5); gs->SetMarkerColor(kBlack); gs->SetLineColor(kGray + 1);
    gs->Draw("P same");
    const double mean = tot && (*tot)[1] > 0 ? (*tot)[0] / (*tot)[1] : 0;
    TLine l; l.SetLineColor(kRed + 1); l.SetLineStyle(2); l.SetLineWidth(2);
    if (mean > 0) l.DrawLine(x0, mean, x1, mean);
    TLine one; one.SetLineStyle(3); one.SetLineColor(kGray + 2); one.DrawLine(x0, 1, x1, 1);
    TLatex t; t.SetNDC(); t.SetTextSize(0.065);
    if (v == 0) t.DrawLatex(0.10, 0.82, "#bf{#it{sPHENIX}} Internal   Au+Au, Photon 12 GeV + MBD / MB scaled, |#it{v}_{z}| < 10 cm, 0-100%");
    t.DrawLatex(0.10, v == 0 ? 0.08 : 0.20, Form("%s 15-20 GeV: all %d runs; summed %.3f", vt[v], nShown, mean));
  }
  c->Print(dir + "/pdfs/runeff_vz10.pdf");

  // (2) hot towers per run, per 1000 control clusters
  auto *hc = (TH1 *)f->Get("h_control_run");
  TCanvas *c2 = new TCanvas("c2", "c2", 1400, 900);
  c2->Divide(1, 2, 0, 0);
  const char *tn[2] = {"h_tower1_run", "h_tower2_run"};
  const char *tl[2] = {"tower 1: #phi = 1.362, #eta_{vtx} -0.71 to -0.53, #it{E} 31-34.5 GeV (seen only for #it{v}_{z} #approx -60 to -40 cm)",
                       "tower 2: #phi = -0.160, |#eta| < 0.25, #it{E} 34.5-37 GeV"};
  for (int i = 0; i < 2; i++) {
    c2->cd(i + 1);
    gPad->SetLeftMargin(0.08); gPad->SetRightMargin(0.02); gPad->SetTopMargin(i == 0 ? 0.08 : 0.02); gPad->SetBottomMargin(i == 0 ? 0.02 : 0.14);
    auto *h = (TH1 *)f->Get(tn[i]);
    if (!h || !hc) continue;
    std::vector<double> X, Y, E;
    double ymax = 0;
    for (int b = 1; b <= h->GetNbinsX(); b++) {
      const double c = hc->GetBinContent(b);
      if (c < 50) continue;  // skip runs with too few clusters for a rate
      const double n = h->GetBinContent(b);
      if (!std::isfinite(n)) continue;
      X.push_back(h->GetBinCenter(b)); Y.push_back(1000 * n / c); E.push_back(1000 * std::sqrt(n) / c);
      ymax = std::max(ymax, Y.back());
    }
    frame(0, 1.3 * ymax + 0.1, "per 1000 clusters #it{E} > 15 GeV");
    std::vector<double> zero(X.size(), 0);
    auto *g = new TGraphErrors(X.size(), X.data(), Y.data(), zero.data(), E.data());
    g->SetMarkerStyle(20); g->SetMarkerSize(0.45); g->SetMarkerColor(i == 0 ? kRed + 1 : kAzure + 2); g->SetLineColor(kGray + 1);
    g->Draw("P same");
    TLatex t; t.SetNDC(); t.SetTextSize(0.06);
    if (i == 0) t.DrawLatex(0.10, 0.83, "#bf{#it{sPHENIX}} Internal   Au+Au data skim, clusters #it{E}_{T} #geq 12 GeV, all triggers");
    t.DrawLatex(0.10, i == 0 ? 0.72 : 0.88, tl[i]);
  }
  c2->Print(dir + "/pdfs/hottower_runs.pdf");
}
