// Unfold.h — the unfolding shared by the Au+Au step 7 (analysis/step7_unfold.C) and the p+p cross section
// (pp/pp_step3_cross_section.C), so both systems are unfolded by the same code.
//   migration  : RooUnfoldResponse from the step 7 fill histograms (measured reco E_T, generated truth p_T, and their 2D
//                matrix), no overflow bins
//   unfolding  : Bayesian (D'Agostini) iterations, RooUnfoldBayes
//   efficiency : per truth bin, accepted / generated (photons reconstructed as region A in the reco range over fiducial
//                truth photons of the selected events), times an optional per-bin factor (p+p: the vertex efficiency)
//   kept bins  : truth bins inside the reported range with a positive unfolded count and efficiency
// The macro that includes this header loads the library first: R__LOAD_LIBRARY(libRooUnfold).
#ifndef ISOPHOTON_UNFOLD_H
#define ISOPHOTON_UNFOLD_H

#include <RooUnfoldBayes.h>
#include <RooUnfoldResponse.h>
#include <TH1.h>
#include <TH1D.h>
#include <TH2.h>

#include <functional>
#include <memory>
#include <string>
#include <vector>

namespace unfold {

struct Result {
  TH1D* counts = nullptr;       // unfolded prompt photons per truth bin (kept bins only)
  TH1D* efficiency = nullptr;   // efficiency per truth bin (kept bins only)
};

inline std::unique_ptr<RooUnfoldResponse> migration(const TH1* measured, const TH1* generated, const TH2* matrix, const std::string& name)
{
  return std::make_unique<RooUnfoldResponse>(measured, generated, matrix, name.c_str(), "");
}

// unfolds `observed` with `iterations` Bayesian iterations and keeps the truth bins of `edges` inside [lo, hi]
inline Result run(RooUnfoldResponse& response, TH1* observed, int iterations, const TH1* accepted, const TH1* generated,
                  const std::vector<double>& edges, double lo, double hi, const std::string& suffix,
                  const std::function<double(int)>& extraEfficiency = nullptr)
{
  Result r;
  RooUnfoldBayes bayes(&response, observed, iterations);
  bayes.SetVerbose(0);
  const TH1* u = bayes.Hunfold();
  const int nb = (int)edges.size() - 1;
  r.counts = new TH1D(("h_unfolded_" + suffix).c_str(), "Unfolded prompt photons;truth p_{T} [GeV];photons", nb, edges.data());
  r.efficiency = new TH1D(("h_eff_unfold_" + suffix).c_str(), "Efficiency of the unfolded spectrum;truth p_{T} [GeV];efficiency", nb, edges.data());
  r.counts->Sumw2();
  r.efficiency->Sumw2();
  for (int k = 1; k <= nb; ++k) {
    const bool inside = edges[k - 1] > lo - 1e-6 && edges[k] < hi + 1e-6;
    const double all = generated->GetBinContent(k);
    if (!inside || all <= 0) continue;
    double eff = accepted->GetBinContent(k) / all;
    if (extraEfficiency) eff *= extraEfficiency(k);
    const double n = u->GetBinContent(k);
    if (n <= 0 || eff <= 0) continue;
    r.counts->SetBinContent(k, n);
    r.counts->SetBinError(k, u->GetBinError(k));
    r.efficiency->SetBinContent(k, eff);
  }
  return r;
}

// a spectrum corrected for the efficiency and normalised: counts / (efficiency x norm x bin width)
inline TH1D* normalised(const Result& r, double norm, const std::string& name, const std::string& title)
{
  TH1D* h = (TH1D*)r.counts->Clone(name.c_str());
  h->Reset();
  h->SetTitle(title.c_str());
  for (int k = 1; k <= h->GetNbinsX(); ++k) {
    const double eff = r.efficiency->GetBinContent(k);
    if (eff <= 0) continue;
    const double scale = 1 / (eff * norm * h->GetBinWidth(k));
    h->SetBinContent(k, r.counts->GetBinContent(k) * scale);
    h->SetBinError(k, r.counts->GetBinError(k) * scale);
  }
  return h;
}

}  // namespace unfold

#endif
