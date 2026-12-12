// pp_step3_cross_section.C — p+p reference, step 3: the isolated-photon cross section dsigma/dE_T [pb/GeV] from the merged
// p+p data counts (pp_step1_counts.C) and the merged p+p signal simulation (pp_step2_sim.C), in the Au+Au bins
// (common/Binning.h), so that it is the R_AA reference as it is, without rebinning.
//
//   yield       per reco bin, the Poisson likelihood fit of the four ABCD regions (common/AbcdFit.h, as the Au+Au step 6;
//               the data counts carry the L1 trigger weight and enter as effective counts); leakages from the simulation
//   bin-by-bin  dsigma/dE_T = S x c / (L dE_T), c = all truth photons of the sample window / tight isolated signal
//               candidates                                                                                  -> h_xsec_0
//   unfolded    common/Unfold.h, the code of the Au+Au step 7: 2 Bayesian iterations; efficiency = in-range / selected
//               truth photons x vertex efficiency (truth photons with |z| <= 60 cm / all, weighted, Bayesian uniform
//               prior); dsigma/dE_T = U / (efficiency x L dp_T)                                  -> h_xsec_unfolded_0
//   L = 64.3718 pb^-1; no trigger-efficiency factor (the data counts are already corrected by the L1 weight).
//   smoothing   cross-check 1 - c exp(-d E_T) of the per-bin purity; with smooth = 1 the yield is A min(P_smooth, 1).
// Options: 4th argument, a file with R_bkg per reco bin (h_rbkg_0); 5th, smooth = 1.
//
// Usage: root -l -b -q 'pp/pp_step3_cross_section.C("<pp_step1.root>","<pp_step2.root>","<xsec_pp.root>")'

R__LOAD_LIBRARY(libRooUnfold)

#include <TEfficiency.h>
#include <TF1.h>
#include <TFile.h>
#include <TH1D.h>
#include <TH2.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <iostream>
#include <memory>
#include <string>
#include <vector>

#include "../common/AbcdFit.h"
#include "../common/Binning.h"
#include "../common/Unfold.h"

void pp_step3_cross_section(const char* dataFile, const char* simFile, const char* outFile, const char* rbkgFile = "", int smooth = 0)
{
  TH1::AddDirectory(false);
  const double kLumi = 64.3718;   // pb^-1
  const int kIterations = 2;
  const std::vector<double>& E = bins::reco();
  const double eLo = E.front(), eHi = E.back();

  std::unique_ptr<TFile> dat(TFile::Open(dataFile)), mc(TFile::Open(simFile));
  if (!dat || dat->IsZombie() || !mc || mc->IsZombie()) { std::cout << "ERROR: cannot open the inputs\n"; return; }
  int missing = 0;
  auto take = [&](TFile& f, const std::string& name) -> TObject* {
    TObject* o = f.Get(name.c_str());
    if (!o) { std::cout << "ERROR: no " << name << " in " << f.GetName() << "\n"; ++missing; }
    return o;
  };
  const char* regionName[4] = {"tight_iso", "tight_noniso", "nontight_iso", "nontight_noniso"};
  TH1 *counts[4], *signal[4];
  for (int r = 0; r < 4; ++r) {
    counts[r] = (TH1*)take(*dat, std::string("h_") + regionName[r] + "_cluster_0");
    signal[r] = (TH1*)take(*mc, std::string("h_") + regionName[r] + "_cluster_signal_0");
  }
  TH1* truthAll = (TH1*)take(*mc, "h_truth_pT_0");
  TH1* truthVertex = (TH1*)take(*mc, "h_truth_pT_vertexcut_0");
  TH1* truthSelected = (TH1*)take(*mc, "h_truth_pT_selected_0");
  TH1* truthInRange = (TH1*)take(*mc, "h_truth_pT_in_range_0");
  TH1* measured = (TH1*)take(*mc, "h_pT_reco_response_0");
  TH1* generated = (TH1*)take(*mc, "h_pT_truth_response_0");
  TH2* matrix = (TH2*)take(*mc, "h_response_full_0");
  if (missing) return;
  std::vector<double> rbkg(E.size() - 1, 1.);
  if (rbkgFile && rbkgFile[0]) {
    std::unique_ptr<TFile> rf(TFile::Open(rbkgFile));
    rbkg = abcd::rbkgPerBin(rf ? (TH1*)rf->Get("h_rbkg_0") : nullptr, E);
    if (rbkg.empty()) { std::cout << "ERROR: no R_bkg in every bin in " << rbkgFile << "\n"; return; }
  }

  auto make = [&](const std::string& name, const std::string& yTitle) {
    TH1D* h = new TH1D((name + "_0").c_str(), (";E_{T}^{#gamma} [GeV];" + yTitle).c_str(), (int)E.size() - 1, E.data());
    h->Sumw2();
    return h;
  };
  TH1D* prompt = make("h_prompt", "Prompt photons");
  TH1D* promptLo = make("h_prompt_errlo", "Lower error of the prompt photons");
  TH1D* promptHi = make("h_prompt_errhi", "Upper error of the prompt photons");
  TH1D* purityRaw = make("h_purity_raw", "Purity without leakage");
  TH1D* purity = make("h_purity", "Purity S / A");
  TH1D* puritySmooth = make("h_purity_smooth", "Smoothed purity 1 - c exp(-d E_{T})");
  TH1D* leakB = make("h_leak_B", "f_{B}");
  TH1D* leakC = make("h_leak_C", "f_{C}");
  TH1D* leakD = make("h_leak_D", "f_{D}");
  TH1D* binCorr = make("h_correction", "Truth photons per tight isolated signal candidate");
  TH1D* xsecBin = make("h_xsec", "d#sigma/dE_{T} [pb/GeV]");
  TH1D* leakHist[3] = {leakB, leakC, leakD};

  // ---- ABCD likelihood yield and the bin-by-bin correction, per reco bin
  for (int i = 1; i <= prompt->GetNbinsX(); ++i) {
    const double centre = prompt->GetBinCenter(i);
    const int b = counts[0]->GetXaxis()->FindFixBin(centre);
    const double sigA = signal[0]->GetBinContent(b);
    if (!(counts[0]->GetBinContent(b) > 0) || !(sigA > 0)) continue;
    abcd::Region N[4];
    for (int r = 0; r < 4; ++r) N[r] = {counts[r]->GetBinContent(b), counts[r]->GetBinError(b)};
    abcd::Leak L[3];
    for (int r = 1; r < 4; ++r) {
      const double s = signal[r]->GetBinContent(b), f = s / sigA;
      L[r - 1] = {f, s > 0 ? f * std::sqrt(std::pow(signal[r]->GetBinError(b) / s, 2) + std::pow(signal[0]->GetBinError(b) / sigA, 2)) : 0.};
      leakHist[r - 1]->SetBinContent(i, L[r - 1].f);
      leakHist[r - 1]->SetBinError(i, L[r - 1].err);
    }
    const abcd::Result fit = abcd::fit(N, L, rbkg[i - 1]);
    if (!fit.ok) { printf("WARNING: %g-%g GeV: fit failed\n", E[i - 1], E[i]); continue; }
    prompt->SetBinContent(i, fit.S);
    prompt->SetBinError(i, fit.err());
    promptLo->SetBinContent(i, fit.errLo);
    promptHi->SetBinContent(i, fit.errHi);
    purity->SetBinContent(i, fit.purity);
    purity->SetBinError(i, 0.5 * (fit.purityLo + fit.purityHi));
    double raw = 0, rawErr = 0;
    if (abcd::rawPurity(N, raw, rawErr)) {
      purityRaw->SetBinContent(i, raw);
      purityRaw->SetBinError(i, rawErr);
    }
    const int t = truthAll->GetXaxis()->FindFixBin(centre);
    const double ratio = truthAll->GetBinContent(t) / sigA;
    const double ratioRel = std::sqrt(std::pow(truthAll->GetBinError(t) / truthAll->GetBinContent(t), 2) + std::pow(signal[0]->GetBinError(b) / sigA, 2));
    binCorr->SetBinContent(i, ratio);
    binCorr->SetBinError(i, ratio * ratioRel);
  }

  // ---- smoothed purity: cross-check, or the yield with smooth = 1
  TF1* smoothFit = abcd::smoothPurity(purity, "f_purity_smooth_0", eLo, eHi);
  for (int i = 1; i <= purity->GetNbinsX(); ++i) {
    if (!(purity->GetBinContent(i) > 0)) continue;
    const double p = std::min(smoothFit->Eval(purity->GetBinCenter(i)), 1.);
    puritySmooth->SetBinContent(i, p);
    if (!smooth) continue;
    const int b = counts[0]->GetXaxis()->FindFixBin(purity->GetBinCenter(i));
    const double eA = counts[0]->GetBinError(b) * p;
    prompt->SetBinContent(i, counts[0]->GetBinContent(b) * p);
    prompt->SetBinError(i, eA);
    promptLo->SetBinContent(i, eA);
    promptHi->SetBinContent(i, eA);
  }

  // ---- bin-by-bin cross section
  for (int i = 1; i <= prompt->GetNbinsX(); ++i) {
    const double S = prompt->GetBinContent(i), c = binCorr->GetBinContent(i);
    if (!(S > 0) || !(c > 0)) continue;
    const double v = S * c / (kLumi * prompt->GetBinWidth(i));
    xsecBin->SetBinContent(i, v);
    xsecBin->SetBinError(i, v * std::sqrt(std::pow(prompt->GetBinError(i) / S, 2) + std::pow(binCorr->GetBinError(i) / c, 2)));
  }

  // ---- unfolding, with the vertex efficiency of the simulation as an extra factor
  TEfficiency vertexEff(*truthVertex, *truthAll);
  vertexEff.SetName("vertex_efficiency");
  vertexEff.SetUseWeightedEvents();
  vertexEff.SetStatisticOption(TEfficiency::kBUniform);
  auto response = unfold::migration(measured, generated, matrix, "response_0");
  const unfold::Result res = unfold::run(*response, prompt, kIterations, truthInRange, truthSelected, bins::truth(), eLo, eHi, "0",
                                         [&](int k) { return vertexEff.GetEfficiency(k); });
  TH1D* xsecUnf = unfold::normalised(res, kLumi, "h_xsec_unfolded_0", ";p_{T}^{#gamma} [GeV];d#sigma/dp_{T} [pb/GeV]");

  // ---- summary
  printf("== p+p, L = %.4f pb^-1, R_bkg %s, yield %s\n", kLumi, rbkgFile && rbkgFile[0] ? "per bin" : "1", smooth ? "from the smoothed purity" : "per bin");
  printf("  smoothed purity 1 - %.4g exp(-%.4g E_T), chi2/ndf %.1f/%d\n", smoothFit->GetParameter(0), smoothFit->GetParameter(1),
         smoothFit->GetChisquare(), smoothFit->GetNDF());
  printf("  E_T bin   f_B    f_C    f_D    raw     purity                smoothed  correction  bin-by-bin [pb/GeV]       unfolded [pb/GeV]\n");
  for (int i = 1; i <= prompt->GetNbinsX(); ++i) {
    const double a = counts[0]->GetBinContent(counts[0]->GetXaxis()->FindFixBin(prompt->GetBinCenter(i)));
    const int u = xsecUnf->FindFixBin(prompt->GetBinCenter(i));
    printf("  %2.0f-%-3.0f  %.3f  %.3f  %.3f  %6.3f  %6.3f -%.3f +%.3f   %6.3f    %7.3f    %10.4g +- %-9.2g %10.4g +- %.2g\n", E[i - 1], E[i],
           leakB->GetBinContent(i), leakC->GetBinContent(i), leakD->GetBinContent(i), purityRaw->GetBinContent(i), purity->GetBinContent(i),
           a > 0 ? promptLo->GetBinContent(i) / a : 0., a > 0 ? promptHi->GetBinContent(i) / a : 0., puritySmooth->GetBinContent(i),
           binCorr->GetBinContent(i), xsecBin->GetBinContent(i), xsecBin->GetBinError(i), xsecUnf->GetBinContent(u), xsecUnf->GetBinError(u));
  }

  TFile out(outFile, "RECREATE");
  for (TH1* h : std::vector<TH1*>{prompt, promptLo, promptHi, purityRaw, purity, puritySmooth, leakB, leakC, leakD, binCorr, xsecBin, res.counts,
                                  res.efficiency, xsecUnf})
    h->Write();
  smoothFit->Write();
  response->Write();
  vertexEff.Write();
  out.Close();
  std::cout << "Wrote " << outFile << "\n";
}
