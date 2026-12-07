// draw_photon_raa.C: drawing only. Reads hists/spectra_<species>.root (macros/make_spectra.C),
// hists/purity_<species>.root (macros/puritymaker.C) and the NPB cut recorded in hists/<species>_data_hists.root,
// and writes PDFs to drawing/pdfs, including photon_spectrum_<species>.pdf (purity-corrected yield, puritymaker.C "signal"). A purity file without points is reported and not drawn.
// Usage: root -b -q draw_photon_raa.C      (or ./draw.sh; on the laptop, fetch_plots.sh runs it and copies the PDFs)
// Errors drawn are statistical only (purity: bootstrap 16th-84th percentile band); no systematics yet.

void style(TH1 * h, int col, int mk) {
  h->SetLineColor(col); h->SetMarkerColor(col); h->SetMarkerStyle(mk); h->SetMarkerSize(1.1); h->SetLineWidth(2);
}
TCanvas * canvas(const char * n) {
  TCanvas * c = new TCanvas(n, n, 800, 650);
  c->SetLeftMargin(0.15); c->SetRightMargin(0.04); c->SetTopMargin(0.07); c->SetBottomMargin(0.13);
  return c;
}
TString gSel[2];  // selection line per species (pp, auau), from the data histograms
void label(const char * sp, double x = 0.19, double y = 0.86) {
  TLatex l; l.SetNDC(); l.SetTextSize(0.040);
  l.DrawLatex(x, y, "#bf{#it{sPHENIX}} Internal");
  l.DrawLatex(x, y - 0.055, TString(sp) == "pp" ? "#it{p}+#it{p} #sqrt{#it{s}} = 200 GeV" : "Au+Au #sqrt{#it{s}_{NN}} = 200 GeV");
  l.DrawLatex(x, y - 0.11, gSel[TString(sp) == "pp" ? 0 : 1]);
}

void draw_photon_raa() {
  const TString base = gSystem->DirName(gSystem->DirName(gSystem->GetFromPipe("readlink -f " + TString(__FILE__))));
  const TString hd = base + "/hists", pd = base + "/drawing/pdfs";
  gSystem->mkdir(pd, true);
  gStyle->SetOptStat(0); gStyle->SetOptTitle(0); gStyle->SetEndErrorSize(0);
  const char * R[4] = {"A", "B", "C", "D"};
  const int col[4] = {kBlack, kRed + 1, kAzure + 2, kGreen + 2};
  const int mk[4] = {20, 21, 33, 34};
  const char * desc[4] = {"A: isolated, tight", "B: non-isolated, tight", "C: isolated, non-tight", "D: non-isolated, non-tight"};
  std::map<TString, TGraphAsymmErrors *> pur;

  for (TString sp : {"pp", "auau"}) {
    TFile * fdat = TFile::Open(hd + "/" + sp + "_data_hists.root");
    TObject * npb = fdat ? fdat->Get("npb_cut") : nullptr;
    gSel[sp == "pp" ? 0 : 1] = npb ? TString(npb->GetTitle()).ReplaceAll("cluster_npb", "NPB score") : "no NPB cut recorded";
    TFile * f = TFile::Open(hd + "/spectra_" + sp + ".root");
    if (!f || f->IsZombie()) { printf("draw: missing spectra_%s.root (run make_spectra.C)\n", sp.Data()); continue; }

    // spectra
    TCanvas * c = canvas("c_spec_" + sp);
    c->SetLogy();
    TLegend * lg = new TLegend(0.58, 0.68, 0.94, 0.90); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.034);
    double ymax = 0, ymin = 1e30;
    TH1 * s[4];
    for (int i = 0; i < 4; i++) {
      s[i] = (TH1 *)f->Get(Form("spec_%s", R[i]));
      for (int b = 1; b <= s[i]->GetNbinsX(); b++) if (s[i]->GetBinContent(b) > 0) {
        ymax = std::max(ymax, s[i]->GetBinContent(b)); ymin = std::min(ymin, s[i]->GetBinContent(b));
      }
    }
    for (int i = 0; i < 4; i++) {
      style(s[i], col[i], mk[i]);
      s[i]->SetMaximum(ymax * 30); s[i]->SetMinimum(ymin * 0.3);
      s[i]->GetXaxis()->SetTitleOffset(1.1); s[i]->GetYaxis()->SetTitleOffset(1.5);
      s[i]->Draw(i ? "E1 same" : "E1");
      lg->AddEntry(s[i], desc[i], "lp");
    }
    lg->Draw(); label(sp);
    c->SaveAs(pd + "/spectra_" + sp + ".pdf");

    // ratios to region A
    TCanvas * cr = canvas("c_ratio_" + sp);
    TLegend * lr = new TLegend(0.58, 0.72, 0.94, 0.90); lr->SetBorderSize(0); lr->SetFillStyle(0); lr->SetTextSize(0.034);
    double rmax = 0;
    TH1 * r[4] = {nullptr};
    for (int i = 1; i < 4; i++) {
      r[i] = (TH1 *)f->Get(Form("ratio_%s", R[i]));
      for (int b = 1; b <= r[i]->GetNbinsX(); b++) rmax = std::max(rmax, r[i]->GetBinContent(b) + r[i]->GetBinError(b));
    }
    for (int i = 1; i < 4; i++) {
      style(r[i], col[i], mk[i]);
      r[i]->SetMinimum(0); r[i]->SetMaximum(rmax * 1.5);
      r[i]->GetYaxis()->SetTitle("region X / region A");
      r[i]->GetXaxis()->SetTitleOffset(1.1); r[i]->GetYaxis()->SetTitleOffset(1.5);
      r[i]->Draw(i > 1 ? "E1 same" : "E1");
      lr->AddEntry(r[i], Form("%s / A", R[i]), "lp");
    }
    lr->Draw(); label(sp);
    cr->SaveAs(pd + "/ratios_to_A_" + sp + ".pdf");

    TFile * fp = TFile::Open(hd + "/purity_" + sp + ".root");
    if (fp && !fp->IsZombie()) pur[sp] = (TGraphAsymmErrors *)fp->Get("combined");

    // purity-corrected photon spectrum (puritymaker.C "signal") vs. the raw region-A cluster spectrum
    auto * gs = fp && !fp->IsZombie() ? (TGraphAsymmErrors *)fp->Get("signal") : nullptr;
    if (!gs) printf("draw: no signal graph in purity_%s.root (rerun puritymaker.C); photon_spectrum_%s.pdf not drawn\n", sp.Data(), sp.Data());
    else {
      TGraphAsymmErrors * g = new TGraphAsymmErrors();  // drop toy-less points (left at 0,0) and NaN
      for (int i = 0; i < gs->GetN(); i++) {
        if (gs->GetX()[i] == 0 || !std::isfinite(gs->GetY()[i]) || gs->GetY()[i] <= 0) continue;
        const int n = g->GetN();
        g->SetPoint(n, gs->GetX()[i], gs->GetY()[i]);
        g->SetPointError(n, gs->GetErrorXlow(i), gs->GetErrorXhigh(i), gs->GetErrorYlow(i), gs->GetErrorYhigh(i));
      }
      TCanvas * cp = canvas("c_phot_" + sp);
      cp->SetLogy();
      TH1 * a = (TH1 *)s[0]->Clone("specA_" + sp);
      style(a, kGray + 1, 24);
      a->GetYaxis()->SetTitle("counts / GeV");
      a->Draw("E1");
      g->SetMarkerStyle(20); g->SetMarkerSize(1.1); g->SetLineWidth(2);
      g->SetMarkerColor(sp == "pp" ? kBlack : kRed + 1); g->SetLineColor(g->GetMarkerColor());
      g->Draw("P same");
      TLegend * lp = new TLegend(0.56, 0.76, 0.94, 0.90); lp->SetBorderSize(0); lp->SetFillStyle(0); lp->SetTextSize(0.034);
      lp->AddEntry(g, "photons: A #times #it{P}_{A}", "lp");
      lp->AddEntry(a, "region A clusters", "lp");
      lp->Draw(); label(sp);
      TLatex l; l.SetNDC(); l.SetTextSize(0.030);
      l.DrawLatex(0.19, 0.18, "uncorrected for efficiency; bootstrap median, 16-84% band (stat.)");
      cp->SaveAs(pd + "/photon_spectrum_" + sp + ".pdf");
    }
  }

  // purity: one PDF per species (both sets in purity.pdf as well)
  for (auto & [sp, g] : pur) {
    int npt = 0;
    if (g) for (int i = 0; i < g->GetN(); i++) if (g->GetX()[i] != 0 && std::isfinite(g->GetY()[i])) npt++;
    if (npt == 0) { printf("draw: purity_%s.root has no purity points (empty MC leakage input?); purity_%s.pdf not drawn\n", sp.Data(), sp.Data()); continue; }
    TCanvas * c = canvas("c_pur_" + sp);
    TH1F * fr = c->DrawFrame(10, 0, 32, 1.4);
    fr->SetXTitle("cluster #it{p}_{T} [GeV]"); fr->SetYTitle("purity in region A");
    fr->GetXaxis()->SetTitleOffset(1.1); fr->GetYaxis()->SetTitleOffset(1.5);
    // drop points the bootstrap never filled (no entries: left at 0,0 by TGraph)
    TGraphAsymmErrors * gg = new TGraphAsymmErrors();
    for (int i = 0; i < g->GetN(); i++) {
      if (g->GetX()[i] == 0 || !std::isfinite(g->GetY()[i])) continue;
      int n = gg->GetN();
      gg->SetPoint(n, g->GetX()[i], g->GetY()[i]);
      gg->SetPointError(n, g->GetErrorXlow(i), g->GetErrorXhigh(i), g->GetErrorYlow(i), g->GetErrorYhigh(i));
    }
    gg->SetMarkerStyle(20); gg->SetMarkerSize(1.1); gg->SetLineWidth(2);
    gg->SetMarkerColor(sp == "pp" ? kBlack : kRed + 1); gg->SetLineColor(gg->GetMarkerColor());
    gg->Draw("P same");
    TLine one(10, 1, 32, 1); one.SetLineStyle(2); one.Draw();
    label(sp);
    TLatex l; l.SetNDC(); l.SetTextSize(0.032);
    l.DrawLatex(0.19, 0.18, "leakage-corrected ABCD, bootstrap median, 16-84% band (stat.)");
    c->SaveAs(pd + "/purity_" + sp + ".pdf");
  }
}
