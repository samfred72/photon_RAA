// draw_period_maps.C: drawing only. Reads output/period_maps.root (period_maps.C) and writes
//   pdfs/period_frac_missed.pdf   fraction of leading clusters (ET > 15 GeV) missed by Photon 12, 8x8-tower blocks,
//                                 one panel per run period, common z scale 0-1; blocks with < kMinAll clusters blank
//   pdfs/period_n_missed.pdf      number of missed clusters per 8x8-tower block, one panel per run period
// Binning: fine = true (default): 100 x 100 bins over |eta| < 0.7, -pi < phi < pi (PDF names end in _100bins);
//          fine = false: 8 x 8-tower blocks.
// Usage: root -b -q draw_period_maps.C      or  root -b -q 'draw_period_maps.C(false)'

void draw_period_maps(bool fine = true) {
  const TString dir = gSystem->DirName(gSystem->GetFromPipe("readlink -f " + TString(__FILE__)));
  TFile *f = TFile::Open(dir + "/output/period_maps.root");
  if (!f || f->IsZombie()) { printf("draw_period_maps: no output/period_maps.root (run period_maps.C)\n"); return; }
  gSystem->mkdir(dir + "/pdfs", true);
  gStyle->SetOptStat(0); gStyle->SetOptTitle(0);
  gStyle->SetPalette(kRainbow);
  gStyle->SetNumberContours(50);
  const double kMinAll = fine ? 1 : 5;
  const TString pre = fine ? "f" : "", suf = fine ? "_100bins" : "";
  TObject *so = f->Get("selection");
  const TString sel = so ? so->GetTitle() : "";

  for (int mode = 0; mode < 2; mode++) {
    TCanvas *c = new TCanvas(Form("c%d", mode), "", 1800, 1100);
    c->Divide(3, 2, 0.002, 0.002);
    for (int p = 1; p <= 5; p++) {
      c->cd(p);
      gPad->SetLeftMargin(0.13); gPad->SetRightMargin(0.17); gPad->SetTopMargin(0.12); gPad->SetBottomMargin(0.12);
      auto *a = (TH2 *)f->Get(Form("%sall_p%d", pre.Data(), p)), *m = (TH2 *)f->Get(Form("%smiss_p%d", pre.Data(), p)), *fr = (TH2 *)f->Get(Form("%sfrac_p%d", pre.Data(), p));
      if (!a || !m || !fr) { printf("draw_period_maps: missing period %d\n", p); continue; }
      TH2 *h = mode == 0 ? (TH2 *)fr->Clone(Form("fr%d", p)) : (TH2 *)m->Clone(Form("m%d", p));
      for (int x = 0; x <= h->GetNbinsX() + 1; x++) for (int y = 0; y <= h->GetNbinsY() + 1; y++) {
        double v = h->GetBinContent(x, y);
        if (!std::isfinite(v)) v = 0;
        if (mode == 0 && a->GetBinContent(x, y) < kMinAll) v = 0;
        // a block with zero misses is drawn just above 0 so it is coloured (not blank) where there are clusters
        if (a->GetBinContent(x, y) >= (mode == 0 ? kMinAll : 1) && v == 0) v = 1e-4;
        h->SetBinContent(x, y, v);
      }
      if (mode == 0) { h->SetMinimum(0); h->SetMaximum(1); h->GetZaxis()->SetTitle("fraction missed"); }
      else { h->SetMinimum(0); h->GetZaxis()->SetTitle("missed clusters"); }
      h->GetXaxis()->SetRangeUser(fine ? -0.7 : -0.733, fine ? 0.7 : 0.733);
      h->GetXaxis()->SetTitle("cluster #eta"); h->GetYaxis()->SetTitle("cluster #phi");
      h->GetXaxis()->SetTitleSize(0.05); h->GetYaxis()->SetTitleSize(0.05); h->GetZaxis()->SetTitleSize(0.045);
      h->GetXaxis()->SetLabelSize(0.045); h->GetYaxis()->SetLabelSize(0.045); h->GetZaxis()->SetLabelSize(0.04);
      h->GetYaxis()->SetTitleOffset(1.1); h->GetZaxis()->SetTitleOffset(1.3);
      h->Draw("COLZ");
      TLatex t; t.SetNDC(); t.SetTextSize(0.050);
      TString pt = TString(fr->GetTitle());
      pt.Remove(pt.Index(":"));
      t.DrawLatex(0.13, 0.94, Form("%s", pt.Data()));
      t.SetTextSize(0.042);
      t.DrawLatex(0.13, 0.895, Form("missed %.0f of %.0f (%.1f%%)", m->GetEntries(), a->GetEntries(), 100 * m->GetEntries() / a->GetEntries()));
    }
    c->cd(6);
    TLatex t; t.SetNDC(); t.SetTextSize(0.055);
    t.DrawLatex(0.08, 0.80, "#bf{#it{sPHENIX}} Internal   Au+Au");
    t.SetTextSize(0.048); t.DrawLatex(0.08, 0.70, "Photon 12 GeV + MBD / MB scaled");
    t.SetTextSize(0.045);
    t.DrawLatex(0.08, 0.58, "|#it{v}_{z}| < 10 cm, leading cluster |#eta| < 0.7, #it{E}_{T} > 15 GeV");
    t.DrawLatex(0.08, 0.50, "37 runs with no Photon 12 triggers excluded");
    t.DrawLatex(0.08, 0.42, fine ? "100 #times 100 bins (|#eta| < 0.7, full #phi)" : "blocks: 8 #times 8 EMCal towers");
    if (mode == 0) t.DrawLatex(0.08, 0.34, fine ? "blank: no clusters in the bin" : Form("blank: < %.0f clusters in the block", kMinAll));
    c->Print(dir + (mode == 0 ? "/pdfs/period_frac_missed" : "/pdfs/period_n_missed") + suf + ".pdf");
  }
}
