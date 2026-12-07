// draw_trig27_31.C: drawing only. Reads hists/trig27_31_pp.root (macros/trig27_31_spectra.C) and writes
// drawing/pdfs/trig27_31_pp.pdf, one page per selection (NPB > 0.5 first, then no cut; no vertex requirement):
// top, leading-cluster spectra for live bits 31 and 27 (per GeV); bottom, 27/31.
// Usage: root -b -q draw_trig27_31.C
void draw_trig27_31() {
  const TString base = gSystem->DirName(gSystem->DirName(gSystem->GetFromPipe("readlink -f " + TString(__FILE__))));
  TFile * f = TFile::Open(base + "/hists/trig27_31_pp.root");
  if (!f || f->IsZombie()) { printf("draw_trig27_31: missing hists/trig27_31_pp.root\n"); return; }
  gStyle->SetOptStat(0), gStyle->SetOptTitle(0);
  gSystem->mkdir(base + "/drawing/pdfs", true);
  const TString pdf = base + "/drawing/pdfs/trig27_31_pp.pdf";
  TCanvas * c = new TCanvas("c", "c", 800, 850);
  c->Print(pdf + "[");
  for (int s : {1, 0}) {
    TH1D * h31 = (TH1D *)f->Get(Form("h31_s%d", s)), * h27 = (TH1D *)f->Get(Form("h27_s%d", s)), * hr = (TH1D *)f->Get(Form("hratio_s%d", s));
    if (!h31 || !h27 || !hr) continue;
    const TString sel = hr->GetTitle();
    h31 = (TH1D *)h31->Clone(), h27 = (TH1D *)h27->Clone(), hr = (TH1D *)hr->Clone();
    for (TH1D * h : {h31, h27, hr})
      for (int b = 0; b <= h->GetNbinsX() + 1; b++)
        if (!std::isfinite(h->GetBinContent(b)) || !std::isfinite(h->GetBinError(b))) h->SetBinContent(b, 0), h->SetBinError(b, 0);
    h31->Scale(1, "width"), h27->Scale(1, "width");
    c->Clear();
    TPad * pt = new TPad("pt", "", 0, 0.33, 1, 1), * pb = new TPad("pb", "", 0, 0, 1, 0.33);
    pt->SetLeftMargin(0.15), pt->SetRightMargin(0.04), pt->SetTopMargin(0.06), pt->SetBottomMargin(0.015), pt->SetLogy();
    pb->SetLeftMargin(0.15), pb->SetRightMargin(0.04), pb->SetTopMargin(0.03), pb->SetBottomMargin(0.32);
    pt->Draw(), pb->Draw();
    pt->cd();
    h31->SetLineColor(kBlack), h31->SetMarkerColor(kBlack), h31->SetMarkerStyle(20);
    h27->SetLineColor(kRed + 1), h27->SetMarkerColor(kRed + 1), h27->SetMarkerStyle(25);
    h31->GetYaxis()->SetTitle("d#it{N}_{evt}/d#it{p}_{T} [GeV^{-1}]");
    h31->GetYaxis()->SetTitleSize(0.055), h31->GetYaxis()->SetLabelSize(0.048), h31->GetYaxis()->SetTitleOffset(1.25);
    h31->GetXaxis()->SetLabelSize(0), h31->GetXaxis()->SetTitleSize(0);
    h31->SetMinimum(0.3 * std::min(h27->GetMinimum(0), h31->GetMinimum(0))), h31->SetMaximum(30 * h31->GetMaximum());
    h31->Draw("E1"), h27->Draw("E1 same");
    TLegend * lg = new TLegend(0.48, 0.66, 0.94, 0.86);
    lg->SetBorderSize(0), lg->SetFillStyle(0), lg->SetTextSize(0.045);
    lg->AddEntry(h31, "bit 31: Photon 5 GeV", "p");
    lg->AddEntry(h27, "bit 27: Photon 5 GeV + MBD N&S #geq 1", "p");
    lg->Draw();
    TLatex l;
    l.SetNDC(), l.SetTextSize(0.045);
    l.DrawLatex(0.19, 0.86, "#bf{#it{sPHENIX}} Internal");
    l.DrawLatex(0.19, 0.80, "#it{p}+#it{p} #sqrt{#it{s}} = 200 GeV, live triggers");
    l.DrawLatex(0.19, 0.74, "leading cluster |#eta| < 0.7");
    l.DrawLatex(0.19, 0.68, sel);
    pb->cd();
    double lo = 1e9, hi = -1e9;
    for (int b = 1; b <= hr->GetNbinsX(); b++)
      if (hr->GetBinContent(b) > 0) lo = std::min(lo, hr->GetBinContent(b) - hr->GetBinError(b)), hi = std::max(hi, hr->GetBinContent(b) + hr->GetBinError(b));
    if (hi < lo) lo = 0, hi = 1;
    const double pad = 0.15 * (hi - lo) + 0.005;
    hr->SetMinimum(std::max(0., lo - pad)), hr->SetMaximum(std::min(1.05, hi + pad));
    hr->SetLineColor(kBlack), hr->SetMarkerColor(kBlack), hr->SetMarkerStyle(20);
    hr->GetYaxis()->SetTitle("bit 27 / bit 31"), hr->GetYaxis()->SetNdivisions(505);
    hr->GetYaxis()->SetTitleSize(0.11), hr->GetYaxis()->SetLabelSize(0.095), hr->GetYaxis()->SetTitleOffset(0.62);
    hr->GetXaxis()->SetTitleSize(0.12), hr->GetXaxis()->SetLabelSize(0.10), hr->GetXaxis()->SetTitleOffset(1.1);
    hr->Draw("E1");
    if (hr->GetMaximum() > 1) { TLine * one = new TLine(10, 1, 40, 1); one->SetLineStyle(2), one->Draw(); }
    c->Print(pdf);
  }
  c->Print(pdf + "]");
  printf("draw_trig27_31: wrote %s\n", pdf.Data());
}
