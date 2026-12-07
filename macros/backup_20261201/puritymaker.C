// puritymaker.C: photon purity in region A from the ABCD cluster-pT histograms of histmaker.C, with the
// leakage-corrected ABCD solve and 10^4-toy bootstrap of PPG18 (purity_utility::combine), copied here so the
// macro needs no PPG18 library.
// Usage: root -b -q 'puritymaker.C("pp")'      (or "auau")
//   Data: hists/<species>_data_hists.root, hpt0..3 (A, B, C, D; all clusters)
//   MC:   leakage fractions f^X = N_sig^X / N_sig^A from the truth-matched clusters hpt_truthmatched0..3 of
//         p+p: hists/pp_photon_sim_weighted_hists.root (cross-section weighted, add_MC_hists.C)
//         Au+Au: hists/auau_photon_embedded_hists.root (unweighted: the embedded samples carry no weights)
// Output: hists/purity_<species>.root: combined (P_A: bootstrap median, 16th/84th percentiles), combined_C (region C),
//   hcombined (central solve), hcombined_noleak (1 - BC/AD), leakage_B/C/D, bootstrap<i> / bootstrapC<i> per pT bin,
//   and the purity-corrected photon spectrum (signal yield in region A, S = P_A * N_A, per GeV):
//     signal   TGraphAsymmErrors: bootstrap median of S / bin width with the 16th-84th percentile band. S is taken
//              from the same toys as P_A, so the band includes the A, B, C, D and leakage fluctuations together
//              (no double counting of the region-A statistics); statistical only.
//     hsignal  TH1D: central solve S / bin width (no errors).

// Leakage-corrected ABCD solve for the signal S in A: (d - b c) S^2 - (A d + D - B c - C b) S + (A D - B C) = 0,
// root in (0, A) if there is one. Returns false when the solve is undefined.
bool solveABCD(double A, double B, double C, double D, double b, double c, double d, double & S) {
  const double qa = d - b*c, qb = -(A*d + D) + (B*c + C*b), qc = A*D - B*C;
  if (A == 0 || B == 0 || C == 0 || D == 0 || fabs(qa) < 1e-10 || qb*qb - 4*qa*qc < 0) return false;
  const double Sp = (-qb + sqrt(qb*qb - 4*qa*qc))/2/qa, Sm = (-qb - sqrt(qb*qb - 4*qa*qc))/2/qa;
  S = (Sp < A && Sp > 0) ? Sp : Sm;
  return true;
}

void puritymaker(const char * speciesArg = "pp") {
  const TString species = speciesArg;
  const TString histdir = TString(gSystem->DirName(gSystem->DirName(gSystem->GetFromPipe("readlink -f " + TString(__FILE__))))) + "/hists";
  const TString dataFile = histdir + "/" + species + "_data_hists.root";
  const TString mcFile = histdir + (species == "pp" ? "/pp_photon_sim_weighted_hists.root" : "/auau_photon_embedded_hists.root");
  TFile * fd = TFile::Open(dataFile);
  TFile * fm = TFile::Open(mcFile);
  if (!fd || fd->IsZombie() || !fm || fm->IsZombie()) { printf("puritymaker: cannot open %s or %s\n", dataFile.Data(), mcFile.Data()); return; }

  TH1D * h[4]; // for ABCD
  TH1D * hp[4];
  TH1D * fp[4];
  for (int i = 0; i < 4; i++) {
    h[i] = (TH1D*)fd->Get(Form("hpt%i",i));
    hp[i] = (TH1D*)fm->Get(Form("hpt_truthmatched%i",i));
    if (!h[i] || !hp[i]) { printf("puritymaker: missing hpt%i in %s or hpt_truthmatched%i in %s (rerun histmaker.C)\n", i, dataFile.Data(), i, mcFile.Data()); return; }
    fp[i] = (TH1D*)hp[i]->Clone(Form("fp%i",i));
    fp[i]->Divide(hp[i],hp[0]);
  }

  const TString outfile = histdir + "/purity_" + species + ".root";
  TFile * fout = TFile::Open(outfile, "RECREATE");
  const int nb = h[0]->GetNbinsX();
  TGraphAsymmErrors * od = new TGraphAsymmErrors(nb);
  od->SetName("combined");
  TGraphAsymmErrors * odC = new TGraphAsymmErrors(nb);
  odC->SetName("combined_C");
  TH1D * oH = (TH1D*)h[0]->Clone("hcombined");                oH->Reset("ICES");
  TH1D * oH_noleak = (TH1D*)h[0]->Clone("hcombined_noleak");  oH_noleak->Reset("ICES");
  TGraphAsymmErrors * oS = new TGraphAsymmErrors(nb);
  oS->SetName("signal");
  oS->SetTitle(Form("%s purity-corrected photon yield;cluster #it{p}_{T} [GeV];photons / GeV", species.Data()));
  TH1D * oHS = (TH1D*)h[0]->Clone("hsignal");  oHS->Reset("ICES");
  oHS->SetTitle(Form("%s purity-corrected photon yield, central solve;cluster #it{p}_{T} [GeV];photons / GeV", species.Data()));
  TRandom3 rand;  // default seed: equal inputs give identical results
  for (int i = 0; i < nb; i++) {
    TH1D * H = new TH1D(Form("bootstrap%i",i), ";bootstrapped value; counts", 100, -0.2, 1.5);
    TH1D * HC = new TH1D(Form("bootstrapC%i",i), ";bootstrapped value; counts", 100, -0.2, 1.5);
    std::vector<double> sig;  // bootstrapped signal yield S in region A
    sig.reserve(10000);
    auto v = [&](TH1D * x) { return rand.Gaus(x->GetBinContent(i+1), x->GetBinError(i+1)); };
    for (int j = 0; j < 10000; j++) {
      double A = v(h[0]), B = v(h[1]), C = v(h[2]), D = v(h[3]);
      v(fp[0]);  // f^A = 1: drawn only to keep the same random sequence as PPG18
      double b = v(fp[1]), c = v(fp[2]), d = v(fp[3]);
      double S;
      if (!solveABCD(A, B, C, D, b, c, d, S)) continue;
      H->Fill(S/A);
      sig.push_back(S);
      HC->Fill(c*S/C);  // region-C purity, signal n_s^C = c*S
    }
    const double A = h[0]->GetBinContent(i+1), B = h[1]->GetBinContent(i+1), C = h[2]->GetBinContent(i+1), D = h[3]->GetBinContent(i+1);
    double S;
    if (solveABCD(A, B, C, D, fp[1]->GetBinContent(i+1), fp[2]->GetBinContent(i+1), fp[3]->GetBinContent(i+1), S)) {
      oH->SetBinContent(i+1, S/A);
      oH_noleak->SetBinContent(i+1, 1 - B*C/A/D);
      oHS->SetBinContent(i+1, S / h[0]->GetBinWidth(i+1));
    }
    double probs[3] = {0.16, 0.50, 0.84}, q[3];
    const double x = h[0]->GetBinCenter(i+1), ex = h[0]->GetBinWidth(i+1)/2;
    if (H->GetEntries() > 0) {
      H->GetQuantiles(3, q, probs);
      od->SetPoint(i, x, q[1]);
      od->SetPointError(i, ex, ex, q[1] - q[0], q[2] - q[1]);
      printf("  pT %4.0f-%4.0f  P_A = %.3f -%.3f/+%.3f  (central solve %.3f, no leakage %.3f, %.0f toys)\n", x - ex, x + ex,
             q[1], q[1] - q[0], q[2] - q[1], oH->GetBinContent(i+1), oH_noleak->GetBinContent(i+1), H->GetEntries());
    }
    if (!sig.empty()) {
      double qs[3];
      TMath::Quantiles(sig.size(), 3, sig.data(), qs, probs, false);
      const double w = 2 * ex;
      oS->SetPoint(i, x, qs[1] / w);
      oS->SetPointError(i, ex, ex, (qs[1] - qs[0]) / w, (qs[2] - qs[1]) / w);
    }
    if (HC->GetEntries() > 0) {
      HC->GetQuantiles(3, q, probs);
      odC->SetPoint(i, x, q[1]);
      odC->SetPointError(i, ex, ex, q[1] - q[0], q[2] - q[1]);
    }
    fout->cd();
    H->Write();
    HC->Write();
  }
  fout->cd();
  od->Write();
  odC->Write();
  oH->Write();
  oH_noleak->Write();
  oS->Write();
  oHS->Write();
  // MC leakage fractions f^B, f^C, f^D
  const char * letters[4] = {"A","B","C","D"};
  for (int i = 1; i < 4; i++) fp[i]->Write(Form("leakage_%s", letters[i]));
  TNamed("data", dataFile.Data()).Write();
  TNamed("mc", mcFile.Data()).Write();
  fout->Close();
  cout << "Wrote " << outfile << endl;
}
