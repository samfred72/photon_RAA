// draw_trigeff.C: drawing only. Reads output/trigeff_auau.root (make_trigeff.C) and writes pdfs/:
//   trigeff_auau_lead_et.pdf       photon10 and photon12 vs leading photon-cluster ET, |vz| cut from the argument, 0-100%
//   trigeff_auau_lead_et_cent.pdf  photon12 vs leading cluster ET by centrality
//   trigeff_auau_max_e.pdf         photon10 and photon12 vs highest EMCal cluster E
//   trigeff_auau_<var>_dist.pdf     the distributions behind the photon12 curves: denominator (scaled MB)
//                                   and numerator (scaled MB && live photon12), |vz|<60, 0-100%, log scale
//   trigeff_auau_etaphi.pdf          eta-phi of clusters with ET > 15 GeV in scaled-MB events where Photon 12 did NOT
//                                   fire (left) and did fire (right), |vz|<60
// 50 bins of 1 GeV, 0-50. Errors: Clopper-Pearson 68% (statistical only).
// Note: Au+Au fat trees keep photon clusters only above 12 GeV, so the lead-ET curves start at 12 GeV.
// Usage: root -b -q 'draw_trigeff.C("vz10")'   (selection vz10 [default], vz60 or all; or ./draw_trigeff.sh [sel])
// PDFs are named trigeff_auau_<plot>_<sel>.pdf.

TCanvas *canvas(const char *n) {
  TCanvas *c = new TCanvas(n, n, 800, 650);
  c->SetLeftMargin(0.13); c->SetRightMargin(0.04); c->SetTopMargin(0.06); c->SetBottomMargin(0.13);
  return c;
}
void frame(const char *xt) {
  TH1F *f = gPad->DrawFrame(0, 0, 50, 1.6);
  f->SetXTitle(xt); f->SetYTitle("trigger efficiency");
  f->GetXaxis()->SetTitleSize(0.05); f->GetYaxis()->SetTitleSize(0.05);
  f->GetXaxis()->SetLabelSize(0.045); f->GetYaxis()->SetLabelSize(0.045); f->GetYaxis()->SetTitleOffset(1.15);
  TLine l; l.SetLineStyle(2); l.SetLineColor(kGray + 1); l.DrawLine(0, 1, 50, 1);
}
void label(const char *sel) {
  TLatex t; t.SetNDC(); t.SetTextSize(0.040);
  t.DrawLatex(0.17, 0.88, "#bf{#it{sPHENIX}} Internal");
  t.DrawLatex(0.17, 0.83, "Au+Au #sqrt{#it{s}_{NN}} = 200 GeV");
  t.DrawLatex(0.17, 0.78, sel);
}
TGraphAsymmErrors *get(TFile *f, const char *n, int col, int mk) {
  auto *g = (TGraphAsymmErrors *)f->Get(n);
  if (!g) { printf("draw_trigeff: missing %s\n", n); return nullptr; }
  g->SetLineColor(col); g->SetMarkerColor(col); g->SetMarkerStyle(mk); g->SetMarkerSize(1.0); g->SetLineWidth(2);
  return g;
}

void draw_trigeff(TString vsel = "vz10") {
  const TString dir = gSystem->DirName(gSystem->GetFromPipe("readlink -f " + TString(__FILE__)));
  TFile *f = TFile::Open(dir + "/output/trigeff_auau.root");
  if (!f || f->IsZombie()) { printf("draw_trigeff: no output/trigeff_auau.root (run make_trigeff.C)\n"); return; }
  gSystem->mkdir(dir + "/pdfs", true);
  gStyle->SetOptStat(0); gStyle->SetOptTitle(0); gStyle->SetEndErrorSize(0);
  const char *xlead = "leading photon-cluster #it{E}_{T} [GeV]", *xmax = "highest EMCal cluster #it{E} [GeV]";
  const TString vcut = vsel == "vz10" ? "|#it{v}_{z}| < 10 cm" : vsel == "vz60" ? "|#it{v}_{z}| < 60 cm" : "MB vertex < 150 cm";
  const TString selS = "MB scaled reference, " + vcut;
  const char *sel = selS.Data();

  for (TString v : {"lead_et", "max_e"}) {
    TCanvas *c = canvas("c_" + v);
    frame(v == "lead_et" ? xlead : xmax); label(Form("%s, 0-100%%", sel));
    TLegend *leg = new TLegend(0.17, 0.66, 0.92, 0.75); leg->SetNColumns(2); leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextSize(0.038);
    auto *g10 = get(f, "eff_photon10_" + v + "_" + vsel + "_c0_100", kAzure + 2, 21);
    auto *g12 = get(f, "eff_photon12_" + v + "_" + vsel + "_c0_100", kBlack, 20);
    if (g10) { g10->Draw("P same"); leg->AddEntry(g10, "Photon 10 GeV", "lp"); }
    if (g12) { g12->Draw("P same"); leg->AddEntry(g12, "Photon 12 GeV + MBD", "lp"); }
    leg->Draw();
    c->Print(dir + "/pdfs/trigeff_auau_" + v + "_" + vsel + ".pdf");
  }

  TCanvas *c = canvas("c_cent");
  frame(xlead); label(Form("Photon 12 GeV + MBD, %s", sel));
  TLegend *leg = new TLegend(0.17, 0.64, 0.90, 0.76); leg->SetNColumns(3); leg->SetBorderSize(0); leg->SetFillStyle(0); leg->SetTextSize(0.036);
  const char *cn[5] = {"c0_10", "c10_30", "c30_50", "c50_80", "c80_100"}, *cl[5] = {"0-10%", "10-30%", "30-50%", "50-80%", "80-100%"};
  const int col[5] = {kRed + 1, kOrange + 7, kGreen + 2, kAzure + 2, kViolet + 1}, mk[5] = {20, 21, 33, 34, 47};
  for (int i = 0; i < 5; i++)
    if (auto *g = get(f, Form("eff_photon12_lead_et_%s_%s", vsel.Data(), cn[i]), col[i], mk[i])) { g->Draw("P same"); leg->AddEntry(g, cl[i], "lp"); }
  leg->Draw();
  c->Print(dir + "/pdfs/trigeff_auau_lead_et_cent_" + vsel + ".pdf");

  // distributions that enter the photon12 efficiency
  for (TString v : {"lead_et", "max_e"}) {
    auto *d = (TH1 *)f->Get("den_photon12_" + v + "_" + vsel + "_c0_100"), *n = (TH1 *)f->Get("num_photon12_" + v + "_" + vsel + "_c0_100");
    if (!d || !n) { printf("draw_trigeff: missing distributions for %s\n", v.Data()); continue; }
    for (TH1 *h : {d, n}) for (int b = 0; b <= h->GetNbinsX() + 1; b++)
      if (!std::isfinite(h->GetBinContent(b))) { h->SetBinContent(b, 0); h->SetBinError(b, 0); }
    TCanvas *cd = canvas("cd_" + v); cd->SetLogy();
    d->SetLineColor(kBlack); d->SetMarkerColor(kBlack); d->SetMarkerStyle(20); d->SetLineWidth(2);
    n->SetLineColor(kRed + 1); n->SetMarkerColor(kRed + 1); n->SetMarkerStyle(24); n->SetLineWidth(2);
    d->SetMinimum(0.5); d->SetMaximum(d->GetMaximum() * 3000);
    d->GetXaxis()->SetTitle(v == "lead_et" ? xlead : xmax); d->GetYaxis()->SetTitle("events / 1 GeV");
    d->GetXaxis()->SetTitleSize(0.05); d->GetYaxis()->SetTitleSize(0.05); d->GetYaxis()->SetTitleOffset(1.15);
    d->GetXaxis()->SetLabelSize(0.045); d->GetYaxis()->SetLabelSize(0.045);
    d->Draw("PE"); n->Draw("PE same");
    label(Form("%s, 0-100%%", sel));
    TLegend *l = new TLegend(0.17, 0.62, 0.80, 0.74); l->SetBorderSize(0); l->SetFillStyle(0); l->SetTextSize(0.038);
    l->AddEntry(d, "denominator: MB scaled", "lp"); l->AddEntry(n, "numerator: MB scaled && Photon 12 live", "lp"); l->Draw();
    cd->Print(dir + "/pdfs/trigeff_auau_" + v + "_dist_" + vsel + ".pdf");
  }

  // eta-phi maps: clusters ET > 15 GeV, scaled MB, Photon 12 not fired / fired
  TH2 *mNo = (TH2 *)f->Get("etaphi_photon12_notfired_" + vsel), *mYes = (TH2 *)f->Get("etaphi_photon12_fired_" + vsel);
  if (!mNo || !mYes) { printf("draw_trigeff: no eta-phi maps in trigeff_auau.root (rerun trigeff jobs, merge.sh, make_trigeff.C)\n"); return; }
  gStyle->SetPalette(kBird);
  TCanvas *cm = new TCanvas("c_etaphi", "c_etaphi", 1500, 650);
  cm->Divide(2, 1, 0.002, 0.002);
  const char *mt[2] = {"Photon 12 #bf{not} fired", "Photon 12 fired"};
  TH2 *mm[2] = {mNo, mYes};
  for (int i = 0; i < 2; i++) {
    cm->cd(i + 1);
    gPad->SetLeftMargin(0.11); gPad->SetRightMargin(0.15); gPad->SetTopMargin(0.12); gPad->SetBottomMargin(0.12);
    TH2 *h = mm[i];
    for (int bx = 0; bx <= h->GetNbinsX() + 1; bx++) for (int by = 0; by <= h->GetNbinsY() + 1; by++)
      if (!std::isfinite(h->GetBinContent(bx, by))) h->SetBinContent(bx, by, 0);
    h->GetXaxis()->SetTitle("cluster #eta"); h->GetYaxis()->SetTitle("cluster #phi");
    h->GetXaxis()->SetTitleSize(0.05); h->GetYaxis()->SetTitleSize(0.05); h->GetYaxis()->SetTitleOffset(1.0);
    h->GetZaxis()->SetTitle("clusters"); h->GetZaxis()->SetTitleOffset(1.2);
    h->Draw("COLZ");
    TLatex t; t.SetNDC(); t.SetTextSize(0.042);
    h->GetXaxis()->SetRangeUser(-0.75, 0.75);
    t.SetTextSize(0.040);
    t.DrawLatex(0.11, 0.955, Form("#bf{#it{sPHENIX}} Internal   Au+Au, MB scaled, %s", vcut.Data()));
    t.DrawLatex(0.11, 0.905, Form("clusters #it{E}_{T} > 15 GeV, %s: %.0f clusters", mt[i], h->GetEntries()));
  }
  cm->Print(dir + "/pdfs/trigeff_auau_etaphi_" + vsel + ".pdf");
}
