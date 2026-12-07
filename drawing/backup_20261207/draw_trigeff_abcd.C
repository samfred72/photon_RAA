// draw_trigeff_abcd.C: drawing only. Reads hists/trigeff_abcd_{auau,pp}.root (macros/trigeff_abcd.C) and, when present,
// hists/trigcorr_<species>.root (the efficiency compute_raa.C applies); writes drawing/pdfs/trigeff_abcd.pdf:
// one page per Au+Au class (0-10, 10-30, 30-50, 50-80, 0-80%) and one for p+p: per-cluster efficiency in regions A-D and
// the leading-cluster definition (stat. bars, Clopper-Pearson 68%).
// Usage: root -b -q draw_trigeff_abcd.C
void draw_trigeff_abcd() {
  const TString base = gSystem->DirName(gSystem->DirName(gSystem->GetFromPipe("readlink -f " + TString(__FILE__))));
  const TString pdf = base + "/drawing/pdfs/trigeff_abcd.pdf";
  gSystem->mkdir(base + "/drawing/pdfs", true);
  gStyle->SetOptStat(0), gStyle->SetOptTitle(0), gStyle->SetEndErrorSize(0);
  TCanvas * c = new TCanvas("c", "c", 800, 650);
  c->SetLeftMargin(0.14), c->SetRightMargin(0.04), c->SetTopMargin(0.06), c->SetBottomMargin(0.13);
  c->Print(pdf + "[");
  const char * rn[5] = {"A", "B", "C", "D", "lead"};
  const char * rl[5] = {"region A (iso, tight)", "region B (non-iso, tight)", "region C (iso, non-tight)", "region D (non-iso, non-tight)",
                        "leading cluster (any)"};
  const int col[5] = {kBlack, kRed + 1, kAzure + 2, kGreen + 2, kGray + 1};
  const int mk[5] = {20, 21, 33, 34, 24};
  const char * cls[5] = {"0-10%", "10-30%", "30-50%", "50-80%", "0-80%"};
  for (TString sp : {"auau", "pp"}) {
    TFile * f = TFile::Open(base + "/hists/trigeff_abcd_" + sp + ".root");
    if (!f || f->IsZombie()) { printf("draw_trigeff_abcd: missing hists/trigeff_abcd_%s.root\n", sp.Data()); continue; }
    TFile * fc = TFile::Open(base + "/hists/trigcorr_" + sp + ".root");
    const int npage = sp == "auau" ? 5 : 1;
    for (int k = 0; k < npage; k++) {
      const TString sfx = sp == "auau" ? Form("_c%d", k) : "";
      c->cd(), c->Clear();
      TH1 * fr = gPad->DrawFrame(10, 0.6, 32, 1.12);
      fr->SetXTitle("cluster #it{p}_{T} [GeV]"), fr->SetYTitle("photon-trigger efficiency");
      fr->GetXaxis()->SetTitleSize(0.05), fr->GetYaxis()->SetTitleSize(0.05), fr->GetYaxis()->SetTitleOffset(1.25);
      TLine ln;
      ln.SetLineStyle(3), ln.DrawLine(10, 1, 32, 1);
      TLegend * lg = new TLegend(0.40, 0.16, 0.95, 0.42);
      lg->SetBorderSize(0), lg->SetFillStyle(0), lg->SetTextSize(0.032);
      for (int r = 0; r < 5; r++) {
        auto * g0 = (TGraphAsymmErrors *)f->Get(Form("eff_%s", rn[r]) + sfx);
        auto * p = (TH1 *)f->Get(Form("plateau_%s", rn[r]) + sfx);
        if (!g0) continue;
        auto * g = (TGraphAsymmErrors *)g0->Clone();
        for (int i = 0; i < g->GetN(); i++) {
          if (!std::isfinite(g->GetPointY(i))) g->SetPoint(i, g->GetPointX(i), 0);
          g->SetPoint(i, g->GetPointX(i) + 0.3 * (r - 2), g->GetPointY(i));
        }
        g->SetMarkerStyle(mk[r]), g->SetMarkerColor(col[r]), g->SetLineColor(col[r]), g->SetMarkerSize(1.2), g->Draw("P same");
        lg->AddEntry(g, p ? Form("%s: %.3f #pm %.3f", rl[r], p->GetBinContent(1), p->GetBinError(1)) : rl[r], "p");
      }
      if (fc && !fc->IsZombie()) {
        TH1 * e = (TH1 *)fc->Get(sp == "auau" ? Form("eff_c%d", k) : "eff");
        if (e) {
          e = (TH1 *)e->Clone();
          for (int b = 0; b <= e->GetNbinsX() + 1; b++) { if (!std::isfinite(e->GetBinContent(b))) e->SetBinContent(b, 0); e->SetBinError(b, 0); }
          e->SetLineColor(kMagenta + 1), e->SetLineStyle(2), e->SetLineWidth(2), e->Draw("hist same");
          lg->AddEntry(e, "applied now (trigcorr)", "l");
        }
      }
      lg->Draw();
      TLatex l;
      l.SetNDC(), l.SetTextSize(0.036);
      l.DrawLatex(0.18, 0.88, "#bf{#it{sPHENIX}} Internal");
      l.DrawLatex(0.18, 0.83, sp == "auau" ? Form("Au+Au %s, |#it{z}_{vtx}| < 10 cm", cls[k]) : "#it{p}+#it{p}, |#it{z}_{vtx}| < 60 cm");
      l.DrawLatex(0.18, 0.78, sp == "auau" ? "N(bit 14 scaled && bit 23 live) / N(bit 14 scaled)" : "N(bit 10 scaled && bit 30 live) / N(bit 10 scaled)");
      l.DrawLatex(0.18, 0.73, "per cluster, NPB > 0.5; plateau in legend");
      c->Print(pdf);
    }
  }
  c->Print(pdf + "]");
  printf("draw_trigeff_abcd: wrote %s\n", pdf.Data());
}
