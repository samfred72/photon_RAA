// draw_zacc_pp.C: drawing only. Reads hists/zacc_pp.root (macros/zacc_pp.C); writes drawing/pdfs/zacc_pp.pdf:
// reconstructed MBD z_vtx of region-A photon events, data vs PYTHIA (SI+DI, w_event), unit-normalized, |z| < 10 marked.
// Usage: root -b -q draw_zacc_pp.C
void draw_zacc_pp() {
  const TString base = gSystem->DirName(gSystem->DirName(gSystem->GetFromPipe("readlink -f " + TString(__FILE__))));
  TFile * f = TFile::Open(base + "/hists/zacc_pp.root");
  if (!f || f->IsZombie()) { printf("draw_zacc_pp: missing hists/zacc_pp.root\n"); return; }
  gStyle->SetOptStat(0), gStyle->SetOptTitle(0);
  TH1 * d = (TH1 *)f->Get("hz_data_A")->Clone("d"), * s = (TH1 *)f->Get("hz_sim_A")->Clone("s"), * a = (TH1 *)f->Get("hz_sim_all")->Clone("a");
  for (TH1 * h : {d, s, a}) {
    for (int b = 0; b <= h->GetNbinsX() + 1; b++) if (!std::isfinite(h->GetBinContent(b))) h->SetBinContent(b, 0), h->SetBinError(b, 0);
    h->Rebin(4);
    h->Scale(1. / h->Integral(0, h->GetNbinsX() + 1), "width");
  }
  TCanvas * c = new TCanvas("c", "c", 800, 650);
  c->SetLeftMargin(0.15), c->SetRightMargin(0.04), c->SetTopMargin(0.07), c->SetBottomMargin(0.13);
  TH1 * fr = c->DrawFrame(-80, 0, 80, 0.026);
  fr->GetXaxis()->SetTitle("reconstructed MBD #it{z}_{vtx} [cm]"), fr->GetYaxis()->SetTitle("1/N dN/d#it{z} [cm^{-1}]");
  fr->GetXaxis()->SetTitleSize(0.05), fr->GetYaxis()->SetTitleSize(0.05), fr->GetYaxis()->SetTitleOffset(1.4);
  TBox bx(-10, 0, 10, 0.026);
  bx.SetFillColorAlpha(kGray, 0.4), bx.DrawClone();
  d->SetLineColor(kBlack), d->SetMarkerColor(kBlack), d->SetMarkerStyle(20), d->SetMarkerSize(0.8);
  s->SetLineColor(kRed + 1), s->SetLineWidth(2), a->SetLineColor(kAzure + 2), a->SetLineWidth(2), a->SetLineStyle(2);
  a->Draw("hist same"), s->Draw("hist same"), d->Draw("E1 same");
  auto par = [&](const char * n) { auto * p = (TParameter<double> *)f->Get(n); return p ? p->GetVal() : NAN; };
  TLegend * lg = new TLegend(0.17, 0.62, 0.60, 0.80);
  lg->SetBorderSize(0), lg->SetFillStyle(0), lg->SetTextSize(0.034);
  lg->AddEntry(d, Form("data, region-A #gamma (P_{|z|<10} = %.3f)", par("f10_data_A")), "p");
  lg->AddEntry(s, Form("PYTHIA, region-A #gamma (P_{|z|<10} = %.3f)", par("f10_sim_A")), "l");
  lg->AddEntry(a, Form("PYTHIA, all w/ vertex (P_{|z|<10} = %.3f)", par("f10_sim_all")), "l");
  lg->Draw();
  TLatex l;
  l.SetNDC(), l.SetTextSize(0.036);
  l.DrawLatex(0.17, 0.86, "#bf{#it{sPHENIX}} Internal   #it{p}+#it{p} #sqrt{#it{s}} = 200 GeV");
  l.DrawLatex(0.17, 0.81, "14 < #it{p}_{T} < 32 GeV, |#eta| < 0.7; grey: |#it{z}| < 10 cm");
  gSystem->mkdir(base + "/drawing/pdfs", true);
  c->Print(base + "/drawing/pdfs/zacc_pp.pdf");
}
