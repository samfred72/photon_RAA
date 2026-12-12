// step7_unfold.C — Step 7 (unfold): Bayesian unfolding of the Au+Au prompt yield, per centrality class
//
//   input      h_prompt_<c> of step 6 (reco E_T bins) and the response histograms of the merged step 7 fill
//   unfolding  common/Unfold.h: response from h_pT_reco_response, h_pT_truth_response, h_response_full; 2 Bayesian
//              iterations; efficiency = h_truth_pT_in_range / h_truth_pT_selected
//   output     h_unfolded_<c> and h_eff_unfold_<c> in the reported truth bins (17-31 GeV), and the response
//
// Usage: root -l -b -q 'analysis/step7_unfold.C("<step 7 merged>","<step 6 out>","<out.root>")'

R__LOAD_LIBRARY(libRooUnfold)

#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>

#include <iostream>
#include <memory>
#include <string>

#include "../common/Binning.h"
#include "../common/CentClasses.h"
#include "../common/Unfold.h"

void step7_unfold(const char* step7File, const char* step6File, const char* outFile)
{
  TH1::AddDirectory(false);
  const int kIterations = 2;
  std::unique_ptr<TFile> sim(TFile::Open(step7File)), yields(TFile::Open(step6File));
  if (!sim || sim->IsZombie() || !yields || yields->IsZombie()) { std::cout << "ERROR: cannot open the inputs\n"; return; }
  TFile out(outFile, "RECREATE");

  for (int k = 0; k < centcls::kN; ++k) {
    const std::string tag = std::to_string(k);
    auto fromSim = [&](const char* base) { return sim->Get((std::string(base) + "_" + tag).c_str()); };
    TH1* measured = (TH1*)fromSim("h_pT_reco_response");
    TH1* generated = (TH1*)fromSim("h_pT_truth_response");
    TH2* matrix = (TH2*)fromSim("h_response_full");
    TH1* accepted = (TH1*)fromSim("h_truth_pT_in_range");
    TH1* fiducial = (TH1*)fromSim("h_truth_pT_selected");
    TH1* prompt = (TH1*)yields->Get(("h_prompt_" + tag).c_str());
    if (!matrix || !prompt) {
      std::cout << "\n== " << centcls::label(k) << ": not in the inputs, skipped\n";
      continue;
    }
    if (!measured || !generated || !accepted || !fiducial) { std::cout << "ERROR: missing a response histogram, class " << tag << "\n"; return; }

    auto response = unfold::migration(measured, generated, matrix, "response_" + tag);
    const unfold::Result res = unfold::run(*response, prompt, kIterations, accepted, fiducial, bins::truth(), bins::kReportLo, bins::kReportHi, tag);

    std::cout << "\n== " << centcls::label(k) << "\n  truth bin    unfolded            efficiency   unfolded / efficiency\n";
    for (int b = 1; b <= res.counts->GetNbinsX(); ++b) {
      const double eff = res.efficiency->GetBinContent(b);
      if (eff <= 0) continue;
      std::cout << Form("  %3.0f-%-4.0f  %8.1f +- %6.1f   %.4f       %9.1f\n", res.counts->GetBinLowEdge(b), res.counts->GetXaxis()->GetBinUpEdge(b),
                        res.counts->GetBinContent(b), res.counts->GetBinError(b), eff, res.counts->GetBinContent(b) / eff);
    }
    out.cd();
    res.counts->Write();
    res.efficiency->Write();
    response->Write();
  }
  out.Close();
  std::cout << "Wrote " << outFile << "\n";
}
