// draw_ppg12_compare.C: drawing only. Reads hists/ppg12_compare.root (macros/ppg12_compare.C) and writes
// drawing/pdfs/ppg12_compare.pdf: top, our p+p cross section vs PPG12 (approx., from its Fig. 54) and JETPHOX;
// bottom, ours / PPG12 and ours / JETPHOX. Statistical errors as bars, systematic as boxes.
// Usage: root -b -q draw_ppg12_compare.C
void draw_ppg12_compare() {
  const TString base = gSystem->DirName(gSystem->DirName(gSystem->GetFromPipe("readlink -f " + TString(__FILE__))));
  TFile * f = TFile::Open(base + "/hists/ppg12_compare.root");
  if (!f || f->IsZombie()) { printf("draw_ppg12_compare: missing hists/ppg12_compare.root\n"); return; }
  gStyle->SetOptStat(0), gStyle->SetOptTitle(0), gStyle->SetEndErrorSize(0);
  auto get = [&](const char * n) {
    auto * g = (TGraphAsymmErrors *)f->Get(n);
    if (!g) return (TGraphAsymmErrors *)nullptr;
    g = (TGraphAsymmErrors *)g->Clone();
    for (int i = g->GetN() - 1; i >= 0; i--)
      if (!std::isfinite(g->GetPointY(i)) || !std::isfinite(g->GetErrorYlow(i)) || !std::isfinite(g->GetErrorYhigh(i)) || g->GetPointY(i) <= 0) g->RemovePoint(i);
    return g;
  };
  auto * gO = get("g_ours"), * gOs = get("g_ours_sys"), * gP = get("g_ppg12"), * gPs = get("g_ppg12_sys"), * gJ = get("g_jetphox");
  auto * rP = get("r_ours_ppg12"), * rJ = get("r_ours_jetphox");
  TCanvas * c = new TCanvas("c", "c", 800, 900);
  TPad * pt = new TPad("pt", "", 0, 0.36, 1, 1), * pb = new TPad("pb", "", 0, 0, 1, 0.36);
  pt->SetLeftMargin(0.15), pt->SetRightMargin(0.04), pt->SetTopMargin(0.05), pt->SetBottomMargin(0.015), pt->SetLogy();
  pb->SetLeftMargin(0.15), pb->SetRightMargin(0.04), pb->SetTopMargin(0.03), pb->SetBottomMargin(0.30);
  pt->Draw(), pb->Draw();
  pt->cd();
  TH1 * h = pt->DrawFrame(11, 0.2, 33, 1000);
  h->GetYaxis()->SetTitle("d^{2}#sigma/d#eta d#it{E}_{T}^{#gamma} [pb/GeV]"), h->GetYaxis()->SetTitleSize(0.055), h->GetYaxis()->SetLabelSize(0.048);
  h->GetYaxis()->SetTitleOffset(1.2), h->GetXaxis()->SetLabelSize(0);
  if (gJ) gJ->SetLineColor(kGreen + 2), gJ->SetLineWidth(3), gJ->Draw("Z same");
  if (gPs) gPs->SetFillColorAlpha(kAzure + 1, 0.35), gPs->SetLineWidth(0), gPs->Draw("2 same");
  if (gOs) gOs->SetFillColorAlpha(kRed + 1, 0.25), gOs->SetLineWidth(0), gOs->Draw("2 same");
  if (gP) gP->SetMarkerStyle(20), gP->SetMarkerColor(kAzure + 2), gP->SetLineColor(kAzure + 2), gP->SetMarkerSize(1.2), gP->Draw("P same");
  if (gO) gO->SetMarkerStyle(25), gO->SetMarkerColor(kRed + 1), gO->SetLineColor(kRed + 1), gO->SetMarkerSize(1.2), gO->SetLineWidth(2), gO->Draw("P same");
  TLegend * lg = new TLegend(0.40, 0.58, 0.94, 0.78);
  lg->SetBorderSize(0), lg->SetFillStyle(0), lg->SetTextSize(0.036);
  if (gO) lg->AddEntry(gO, "this analysis (bin-by-bin)", "p");
  if (gP) lg->AddEntry(gP, "PPG12 (approx., note Fig. 54)", "p");
  if (gJ) lg->AddEntry(gJ, "JETPHOX CT18NLO (note Tab. 9)", "l");
  lg->Draw();
  TLatex l;
  l.SetNDC(), l.SetTextSize(0.042);
  l.DrawLatex(0.19, 0.88, "#bf{#it{sPHENIX}} Internal");
  l.DrawLatex(0.48, 0.88, "#it{p}+#it{p} #sqrt{#it{s}} = 200 GeV");
  l.DrawLatex(0.48, 0.83, "isolated #gamma, |#eta^{#gamma}| < 0.7");
  pb->cd();
  TH1 * hb = pb->DrawFrame(11, 0, 33, 1.6);
  hb->GetXaxis()->SetTitle("#it{E}_{T}^{#gamma} (cluster #it{p}_{T}) [GeV]"), hb->GetYaxis()->SetTitle("ours / reference");
  hb->GetXaxis()->SetTitleSize(0.10), hb->GetXaxis()->SetLabelSize(0.085), hb->GetXaxis()->SetTitleOffset(1.2);
  hb->GetYaxis()->SetTitleSize(0.09), hb->GetYaxis()->SetLabelSize(0.075), hb->GetYaxis()->SetTitleOffset(0.75), hb->GetYaxis()->SetNdivisions(505);
  TLine one(11, 1, 33, 1);
  one.SetLineStyle(2), one.DrawClone();
  if (rJ) { for (int i = 0; i < rJ->GetN(); i++) rJ->SetPointX(i, rJ->GetPointX(i) + 0.3);
            rJ->SetMarkerStyle(26), rJ->SetMarkerColor(kGreen + 2), rJ->SetLineColor(kGreen + 2), rJ->SetMarkerSize(1.2), rJ->Draw("P same"); }
  if (rP) rP->SetMarkerStyle(25), rP->SetMarkerColor(kRed + 1), rP->SetLineColor(kRed + 1), rP->SetMarkerSize(1.2), rP->SetLineWidth(2), rP->Draw("P same");
  TLegend * lb = new TLegend(0.18, 0.80, 0.80, 0.95);
  lb->SetBorderSize(0), lb->SetFillStyle(0), lb->SetTextSize(0.075), lb->SetNColumns(2);
  if (rP) lb->AddEntry(rP, "ours / PPG12", "p");
  if (rJ) lb->AddEntry(rJ, "ours / JETPHOX", "p");
  lb->Draw();
  gSystem->mkdir(base + "/drawing/pdfs", true);
  c->Print(base + "/drawing/pdfs/ppg12_compare.pdf");
}
