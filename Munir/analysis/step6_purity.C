// step6_purity.C — Step 6: prompt-photon yield and purity per E_T bin (ABCD with signal leakage)
//
//   leakage  f_X = S_X / S_A from the signal simulation (h_<region>_cluster_signal_<c> of step 7), X = B, C, D,
//            with their simulation errors                                                          -> h_leak_B/C/D
//   raw      1 - B C / (A D)                                                                        -> h_purity_raw
//   yield    S from a Poisson likelihood fit of the four regions (common/AbcdFit.h): A = S + b, B = f_B S + b x,
//            C = f_C S + b y, D = f_D S + b x y R, with R = R_bkg = 1 and the leakages constrained to their simulation
//            values; MINOS errors                                     -> h_prompt (symmetric error = mean of the two),
//                                                                        h_prompt_errlo, h_prompt_errhi
//   purity   S / A per bin                                                                          -> h_purity
//   smooth   cross-check: P(E_T) = 1 - c exp(-d E_T) fitted to the per-bin purities  -> f_purity_smooth, h_purity_smooth
//            With smooth = 1, h_prompt = A min(P_smooth, 1) instead of the per-bin S (error: the error of A times P).
//   correction  fiducial truth photons / tight isolated signal candidates                          -> h_correction
// Options: 4th argument, a file with R_bkg per reco bin (h_rbkg_<c>); 5th, smooth = 1.
//          Environment STEP6_LEAKSCALE = 7 numbers (one per class index): f_C and f_D multiplied by them.
//
// Usage: root -l -b -q 'analysis/step6_purity.C("<step 1 merged>","<step 7 merged>","<out.root>")'

#include <TF1.h>
#include <TFile.h>
#include <TH1D.h>
#include <TSystem.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

#include "../common/AbcdFit.h"
#include "../common/CentClasses.h"
#include "../common/Binning.h"

void step6_purity(const char* step1File, const char* step7File, const char* outFile, const char* rbkgFile = "", int smooth = 0)
{
  TH1::AddDirectory(false);
  const std::vector<double> pt = bins::reco();
  std::vector<std::string> clsName;
  for (int k = 0; k < centcls::kN; ++k) clsName.push_back(Form("%d_%d", (int)centcls::kLo[k], (int)centcls::kHi[k]));
  std::unique_ptr<TFile> frb;
  if (rbkgFile && rbkgFile[0]) {
    frb.reset(TFile::Open(rbkgFile));
    if (!frb || frb->IsZombie()) { std::cout << "ERROR: cannot open " << rbkgFile << "\n"; return; }
    std::cout << "R_bkg per reco bin from " << rbkgFile << "\n";
  }
  std::unique_ptr<TFile> f1(TFile::Open(step1File)), f7(TFile::Open(step7File));
  if (!f1 || f1->IsZombie() || !f7 || f7->IsZombie()) { std::cout << "ERROR: cannot open the inputs\n"; return; }
  std::cout << "Prompt yield: Poisson likelihood fit per bin; " << (smooth ? "smoothed purity (1 - c exp(-d E_T)) used" : "per-bin yield used")
            << "\n";

  // optional leakage scale for C and D
  std::vector<double> leakScale(centcls::kN, 1.);
  if (const char* ls = gSystem->Getenv("STEP6_LEAKSCALE")) {
    std::string t(ls);
    for (char& ch : t) if (ch == ',') ch = ' ';
    std::istringstream ss(t);
    std::vector<double> v;
    double x;
    while (ss >> x) v.push_back(x);
    if ((int)v.size() != centcls::kN) { std::cout << "ERROR: STEP6_LEAKSCALE needs " << centcls::kN << " values\n"; return; }
    leakScale = v;
    std::cout << "STEP6_LEAKSCALE (f_C, f_D multiplied by):";
    for (double y : v) std::cout << " " << y;
    std::cout << "\n";
  }

  TFile out(outFile, "RECREATE");
  for (int ic = 0; ic < centcls::kN; ++ic) {
    const std::string c = std::to_string(ic);
    const char* cn = clsName[ic].c_str();
    TH1* A = (TH1*)f1->Get(Form("h_A_%s", cn));
    TH1* B = (TH1*)f1->Get(Form("h_B_%s", cn));
    TH1* C = (TH1*)f1->Get(Form("h_C_%s", cn));
    TH1* D = (TH1*)f1->Get(Form("h_D_%s", cn));
    TH1* SA = (TH1*)f7->Get(("h_tight_iso_cluster_signal_" + c).c_str());
    TH1* SB = (TH1*)f7->Get(("h_tight_noniso_cluster_signal_" + c).c_str());
    TH1* SC = (TH1*)f7->Get(("h_nontight_iso_cluster_signal_" + c).c_str());
    TH1* SD = (TH1*)f7->Get(("h_nontight_noniso_cluster_signal_" + c).c_str());
    TH1* truth = (TH1*)f7->Get(("h_truth_pT_selected_" + c).c_str());
    if (!A || !B || !C || !D || !SA || !SB || !SC || !SD || !truth) {
      std::cout << "\n== class " << c << " (" << cn << " %): not in the inputs, skipped\n";
      continue;
    }
    std::vector<double> rbkg(pt.size() - 1, 1.);
    if (frb) {
      rbkg = abcd::rbkgPerBin((TH1*)frb->Get(("h_rbkg_" + c).c_str()), pt);
      if (rbkg.empty()) { std::cout << "ERROR: no R_bkg in every bin for class " << c << " in " << rbkgFile << "\n"; return; }
    }

    auto book = [&](const std::string& name, const std::string& title) {
      TH1D* h = new TH1D((name + "_" + c).c_str(), (clsName[ic] + " %;E_{T}^{#gamma} [GeV];" + title).c_str(), pt.size() - 1, pt.data());
      h->Sumw2();
      return h;
    };
    TH1D* prompt = book("h_prompt", "Prompt photons");
    TH1D* promptLo = book("h_prompt_errlo", "Lower error of the prompt photons");
    TH1D* promptHi = book("h_prompt_errhi", "Upper error of the prompt photons");
    TH1D* purityRaw = book("h_purity_raw", "Purity without leakage");
    TH1D* purity = book("h_purity", "Purity S / A");
    TH1D* puritySmooth = book("h_purity_smooth", "Smoothed purity 1 - c exp(-d E_{T})");
    TH1D* leak[3] = {book("h_leak_B", "f_{B}"), book("h_leak_C", "f_{C}"), book("h_leak_D", "f_{D}")};
    TH1D* correction = book("h_correction", "Bin-by-bin correction");

    for (size_t i = 0; i + 1 < pt.size(); ++i) {
      const int b = A->FindBin(0.5 * (pt[i] + pt[i + 1]));
      const double sa = SA->GetBinContent(b);
      if (A->GetBinContent(b) <= 0 || sa <= 0) continue;
      abcd::Region N[4];
      const TH1* reg[4] = {A, B, C, D};
      for (int k = 0; k < 4; ++k) N[k] = {reg[k]->GetBinContent(b), reg[k]->GetBinError(b)};
      abcd::Leak L[3];
      const TH1* sig[3] = {SB, SC, SD};
      for (int k = 0; k < 3; ++k) {
        const double s = sig[k]->GetBinContent(b), scale = k > 0 ? leakScale[ic] : 1.;
        const double f = scale * s / sa;
        const double rel = s > 0 ? std::hypot(sig[k]->GetBinError(b) / s, SA->GetBinError(b) / sa) : 0;
        L[k] = {f, f * rel};
        leak[k]->SetBinContent(i + 1, f);
        leak[k]->SetBinError(i + 1, f * rel);
      }
      const abcd::Result r = abcd::fit(N, L, rbkg[i]);
      if (!r.ok) { std::cout << Form("WARNING: class %s, %g-%g GeV: fit failed\n", cn, pt[i], pt[i + 1]); continue; }
      prompt->SetBinContent(i + 1, r.S);
      prompt->SetBinError(i + 1, r.err());
      promptLo->SetBinContent(i + 1, r.errLo);
      promptHi->SetBinContent(i + 1, r.errHi);
      purity->SetBinContent(i + 1, r.purity);
      purity->SetBinError(i + 1, 0.5 * (r.purityLo + r.purityHi));
      double raw = 0, rawErr = 0;
      if (abcd::rawPurity(N, raw, rawErr)) {
        purityRaw->SetBinContent(i + 1, raw);
        purityRaw->SetBinError(i + 1, rawErr);
      }
      // truth photons per reconstructed tight isolated signal photon in this bin
      const int t = truth->GetXaxis()->FindFixBin(A->GetBinCenter(b));
      const double nTruth = truth->GetBinContent(t), ratio = nTruth / sa;
      correction->SetBinContent(i + 1, ratio);
      correction->SetBinError(i + 1, ratio * std::sqrt(std::pow(truth->GetBinError(t) / nTruth, 2) + std::pow(SA->GetBinError(b) / sa, 2)));
    }

    // smoothed purity: cross-check, or the yield with smooth = 1
    TF1* fs = abcd::smoothPurity(purity, "f_purity_smooth_" + c, pt.front(), pt.back());
    for (int i = 1; i <= purity->GetNbinsX(); ++i) {
      if (purity->GetBinContent(i) <= 0) continue;
      const double p = std::min(fs->Eval(purity->GetBinCenter(i)), 1.);
      puritySmooth->SetBinContent(i, p);
      if (smooth) {
        const int b = A->FindBin(purity->GetBinCenter(i));
        prompt->SetBinContent(i, A->GetBinContent(b) * p);
        prompt->SetBinError(i, A->GetBinError(b) * p);
        promptLo->SetBinContent(i, A->GetBinError(b) * p);
        promptHi->SetBinContent(i, A->GetBinError(b) * p);
      }
    }

    std::cout << Form("\n== %s %%: smoothed purity 1 - %.4g exp(-%.4g E_T), chi2/ndf %.1f/%d\n", cn, fs->GetParameter(0), fs->GetParameter(1),
                      fs->GetChisquare(), fs->GetNDF());
    std::cout << "  ET bin    f_B     f_C     f_D    raw     purity (fit per bin)     smoothed   S\n";
    for (int i = 1; i <= purity->GetNbinsX(); ++i)
      std::cout << Form("  %2.0f-%2.0f  %6.4f  %6.4f  %6.4f  %6.3f  %6.3f -%.3f +%.3f    %6.3f   %8.1f\n", pt[i - 1], pt[i], leak[0]->GetBinContent(i),
                        leak[1]->GetBinContent(i), leak[2]->GetBinContent(i), purityRaw->GetBinContent(i), purity->GetBinContent(i),
                        promptLo->GetBinContent(i) / std::max(1e-12, A->GetBinContent(A->FindBin(purity->GetBinCenter(i)))),
                        promptHi->GetBinContent(i) / std::max(1e-12, A->GetBinContent(A->FindBin(purity->GetBinCenter(i)))), puritySmooth->GetBinContent(i),
                        prompt->GetBinContent(i));
    out.cd();
    for (TH1D* h : {prompt, promptLo, promptHi, purityRaw, purity, puritySmooth, leak[0], leak[1], leak[2], correction}) h->Write();
    fs->Write();
  }
  out.Close();
  std::cout << "Wrote " << outFile << "\n";
}
