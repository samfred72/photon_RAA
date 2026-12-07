// draw_hotspot_vz.C: drawing only. Reads output/hotspot_vz.root (hotspot_vz.C) and writes
//   pdfs/hotspot_vz.pdf       vertex distribution of E_T > 15 GeV clusters in the hot-spot stripe vs all other
//                             clusters (each normalized to unit area), for all skim events and for scaled MB
//                             events where Photon 12 did not fire
//   pdfs/hotspot_eta_vz.pdf   cluster eta vs vz for clusters in the stripe phi row
// Statistical errors only.
// Usage: root -b -q draw_hotspot_vz.C

void draw_hotspot_vz() {
  const TString dir = gSystem->DirName(gSystem->GetFromPipe("readlink -f " + TString(__FILE__)));
  TFile *f = TFile::Open(dir + "/output/hotspot_vz.root");
  if (!f || f->IsZombie()) { printf("draw_hotspot_vz: no output/hotspot_vz.root (run hotspot_vz.C)\n"); return; }
  gSystem->mkdir(dir + "/pdfs", true);
  gStyle->SetOptStat(0); gStyle->SetOptTitle(0); gStyle->SetEndErrorSize(0);
  TObject *st = f->Get("stripe");
  const TString stripe = st ? st->GetTitle() : "";

  auto clean = [](TH1 *h) {
    for (int b = 0; b <= h->GetNbinsX() + 1; b++)
      if (!std::isfinite(h->GetBinContent(b))) { h->SetBinContent(b, 0); h->SetBinError(b, 0); }
  };

  TCanvas *c = new TCanvas("c", "c", 1500, 650);
  c->Divide(2, 1, 0.002, 0.002);
  const char *sel[2] = {"any", "mb_notfired"}, *selT[2] = {"all skim events", "MB scaled, Photon 12 not fired"};
  for (int i = 0; i < 2; i++) {
    c->cd(i + 1);
    gPad->SetLeftMargin(0.14); gPad->SetRightMargin(0.04); gPad->SetTopMargin(0.06); gPad->SetBottomMargin(0.13);
    auto *hs = (TH1 *)f->Get(Form("vz_stripe_%s", sel[i])), *ho = (TH1 *)f->Get(Form("vz_other_%s", sel[i]));
    if (!hs || !ho) { printf("draw_hotspot_vz: missing %s\n", sel[i]); continue; }
    const double ns = hs->Integral(0, hs->GetNbinsX() + 1), no = ho->Integral(0, ho->GetNbinsX() + 1);
    clean(hs); clean(ho);
    hs->Scale(1. / ns); ho->Scale(1. / no);
    hs->SetLineColor(kRed + 1); hs->SetMarkerColor(kRed + 1); hs->SetMarkerStyle(20); hs->SetLineWidth(2);
    ho->SetLineColor(kBlack); ho->SetMarkerColor(kBlack); ho->SetMarkerStyle(24); ho->SetLineWidth(2);
    hs->SetMaximum(1.45 * std::max(hs->GetMaximum(), ho->GetMaximum())); hs->SetMinimum(0);
    hs->GetXaxis()->SetRangeUser(-80, 80);
    hs->GetXaxis()->SetTitle("event #it{v}_{z} [cm]"); hs->GetYaxis()->SetTitle("fraction of clusters / 4 cm");
    hs->GetXaxis()->SetTitleSize(0.05); hs->GetYaxis()->SetTitleSize(0.05); hs->GetYaxis()->SetTitleOffset(1.35);
    hs->Draw("PE"); ho->Draw("PE same");
    TBox b; b.SetFillColorAlpha(kAzure + 1, 0.15); b.DrawBox(-10, 0, 10, hs->GetMaximum());
    hs->Draw("PE same"); ho->Draw("PE same");
    TLatex t; t.SetNDC(); t.SetTextSize(0.040);
    t.DrawLatex(0.18, 0.88, "#bf{#it{sPHENIX}} Internal   Au+Au");
    t.DrawLatex(0.18, 0.83, selT[i]);
    TLegend *l = new TLegend(0.18, 0.66, 0.70, 0.80); l->SetBorderSize(0); l->SetFillStyle(0); l->SetTextSize(0.034);
    l->AddEntry(hs, Form("stripe (%.0f clusters)", ns), "lp");
    l->AddEntry(ho, Form("all other clusters (%.0f)", no), "lp");
    l->AddEntry((TObject *)nullptr, "shaded: |#it{v}_{z}| < 10 cm", "");
    l->Draw();
    t.SetTextSize(0.030); t.DrawLatex(0.18, 0.62, stripe);
  }
  c->Print(dir + "/pdfs/hotspot_vz.pdf");

  if (auto *h2 = (TH2 *)f->Get("etavz_row")) {
    TCanvas *c2 = new TCanvas("c2", "c2", 800, 650);
    c2->SetLeftMargin(0.13); c2->SetRightMargin(0.15); c2->SetTopMargin(0.10); c2->SetBottomMargin(0.13);
    for (int bx = 0; bx <= h2->GetNbinsX() + 1; bx++) for (int by = 0; by <= h2->GetNbinsY() + 1; by++)
      if (!std::isfinite(h2->GetBinContent(bx, by))) h2->SetBinContent(bx, by, 0);
    gStyle->SetPalette(kBird); c2->SetLogz();
    h2->GetXaxis()->SetRangeUser(-80, 80);
    h2->GetXaxis()->SetTitle("event #it{v}_{z} [cm]"); h2->GetYaxis()->SetTitle("cluster #eta");
    h2->GetXaxis()->SetTitleSize(0.05); h2->GetYaxis()->SetTitleSize(0.05); h2->GetZaxis()->SetTitle("clusters");
    h2->Draw("COLZ");
    TLatex t; t.SetNDC(); t.SetTextSize(0.036);
    t.DrawLatex(0.13, 0.95, "#bf{#it{sPHENIX}} Internal   Au+Au, all skim events");
    t.DrawLatex(0.13, 0.91, Form("clusters #it{E}_{T} > 15 GeV in the #phi = 1.362 tower row"));
    c2->Print(dir + "/pdfs/hotspot_eta_vz.pdf");
  }
}
