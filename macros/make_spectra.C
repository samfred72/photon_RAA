// make_spectra.C: calculation step for the spectra plots (draw_photon_raa.C only reads its output).
// Usage: root -b -q 'make_spectra.C("pp")'      (or "auau")
// Input:  hists/<species>_data_hists.root (histmaker.C: hpt0..3 = cluster pT in ABCD regions A, B, C, D)
// Output: hists/spectra_<species>.root
//   spec_A..D   data cluster yield per GeV (counts / bin width), stat. errors only
//   ratio_B..D  region X / region A, bin by bin (binomial-free: both regions are independent cluster sets)
// NaN/Inf contents and empty-denominator bins are set to 0 with error 0 so drawing never sees them.

void sanitize(TH1 * h) {
  for (int b = 0; b <= h->GetNbinsX() + 1; b++)
    if (!std::isfinite(h->GetBinContent(b)) || !std::isfinite(h->GetBinError(b))) { h->SetBinContent(b, 0); h->SetBinError(b, 0); }
}

void make_spectra(const char * speciesArg = "pp") {
  const TString species = speciesArg;
  const TString histdir = TString(gSystem->DirName(gSystem->DirName(gSystem->GetFromPipe("readlink -f " + TString(__FILE__))))) + "/hists";
  const TString infile = histdir + "/" + species + "_data_hists.root";
  TFile * fin = TFile::Open(infile);
  if (!fin || fin->IsZombie()) { printf("make_spectra: cannot open %s\n", infile.Data()); return; }
  const char * R[4] = {"A", "B", "C", "D"};
  TH1D * h[4];
  for (int i = 0; i < 4; i++) {
    h[i] = (TH1D *)fin->Get(Form("hpt%i", i));
    if (!h[i]) { printf("make_spectra: no hpt%i in %s\n", i, infile.Data()); return; }
    h[i] = (TH1D *)h[i]->Clone(Form("raw_%s", R[i]));
    h[i]->SetDirectory(nullptr);
  }
  const TString outfile = histdir + "/spectra_" + species + ".root";
  TFile * fout = TFile::Open(outfile, "RECREATE");
  for (int i = 0; i < 4; i++) {
    TH1D * s = (TH1D *)h[i]->Clone(Form("spec_%s", R[i]));
    s->Scale(1., "width");
    s->SetTitle(Form("%s data, region %s;cluster #it{p}_{T} [GeV];clusters / GeV", species.Data(), R[i]));
    sanitize(s);
    s->Write();
  }
  for (int i = 1; i < 4; i++) {
    TH1D * r = (TH1D *)h[i]->Clone(Form("ratio_%s", R[i]));
    r->Reset("ICES");
    for (int b = 1; b <= r->GetNbinsX(); b++) {
      const double a = h[0]->GetBinContent(b), x = h[i]->GetBinContent(b);
      if (a <= 0 || x <= 0) continue;  // empty bin: left at 0, not drawn
      r->SetBinContent(b, x / a);
      r->SetBinError(b, x / a * sqrt(pow(h[i]->GetBinError(b) / x, 2) + pow(h[0]->GetBinError(b) / a, 2)));
    }
    r->SetTitle(Form("%s data;cluster #it{p}_{T} [GeV];region %s / region A", species.Data(), R[i]));
    sanitize(r);
    r->Write();
  }
  TNamed("input", infile.Data()).Write();
  fout->Close();
  printf("make_spectra: wrote %s\n", outfile.Data());
}
