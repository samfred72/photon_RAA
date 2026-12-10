// Closure of the photon yield chain in simulation: the inclusive simulation (jets with their prompt photons at the
// generated rate) plays the data and goes through the steps of PhotonXsec.C, with the leakage, the bin-by-bin
// correction, the response and the efficiency taken from the signal simulation; its own truth is the answer.
// In each centrality cell and reco ET bin:
//   purity      true S_A / A (truth-matched signal clusters of the inclusive simulation) and the ABCD estimate S / A
//   R_bkg       A D / (B C) of its background clusters, which the ABCD method takes as 1
//   prompt      S / true S_A, the closure of the ABCD step
//   correction  true S_A x bin-by-bin correction / truth photons, the closure of the correction step alone
//   bin-by-bin  S x bin-by-bin correction / truth photons, and unfolded: S unfolded and divided by the efficiency of the
//               unfolded spectrum, / truth photons (in truth pT bins inside the reco range)
// Truth photons as in PhotonXsec.C: in every event with xsec.event_efficiency_from_mc, else in the selected events.
// Writes <output.directory>/closure_<var_type>.root and prints the tables.
//   root -l -b -q 'histmakers/PhotonClosure.C("configs/auau/config_pj_auau_xsec.yaml")'
#include <RooUnfoldResponse.h>
#include <RooUnfoldBayes.h>
#include "PhotonJetIO.h"
#include "PhotonJetABCD.h"
#include <TEfficiency.h>
#include <TRandom3.h>

namespace {
template <class T> T *Get(TFile &file, const std::string &name)
{
    T *object = dynamic_cast<T *>(file.Get(name.c_str()));
    if (!object) throw std::runtime_error("missing " + name + " in " + file.GetName());
    return object;
}
// value and error of a / b with independent errors
std::pair<double, double> Over(double a, double a_err, double b, double b_err)
{
    if (a <= 0 || b <= 0) return {0, 0};
    return {a / b, a / b * std::hypot(a_err / a, b_err / b)};
}
} // namespace

void PhotonClosure(const std::string &config_path)
{
    try {
        TH1::AddDirectory(false);
        const PJ::ConfigFile file = PJ::ReadConfigFile(config_path);
        const PJ::Config config = PJ::LoadConfig(file.yaml);
        const YAML::Node output = file.yaml["output"], xsec = file.yaml["xsec"];
        const std::string directory = PJ::RequiredString(output, "directory"), variation = PJ::RequiredString(output, "var_type");
        auto spectrum = [&](const char *product) { return PJ::OpenRoot(directory + "/spectrum_" + product + "_" + variation + ".root"); };
        std::unique_ptr<TFile> pseudo = spectrum("sim_inclusive"), sim = spectrum("sim_signal");
        const PJ::BinLayout bins(config);
        const bool event_eff_from_mc = xsec && xsec["event_efficiency_from_mc"].as<int>(0);
        const int iterations = file.yaml["analysis"]["unfold"]["resultit"].as<int>(0);
        const std::vector<double> &pt = config.pT_bins, &pt_truth = config.pT_bins_truth;
        const std::string truth_name = event_eff_from_mc ? "h_truth_pT" : "h_truth_pT_selected";
        const char *regions[4] = {"h_tight_iso_cluster", "h_tight_noniso_cluster", "h_nontight_iso_cluster", "h_nontight_noniso_cluster"};

        std::unique_ptr<TFile> out = PJ::OpenRoot(directory + "/closure_" + variation + ".root", "RECREATE");
        TRandom3 rng(config.random_seed);
        for (int ic = 0; ic < bins.nCentrality(); ++ic) {
            const PJ::BinInfo cell = bins.cell(ic, 0);
            const std::string c = std::to_string(ic);
            TH1 *all[4], *signal[4], *background[4], *leak[4];   // inclusive: all, truth-matched signal, the rest; signal simulation
            for (int r = 0; r < 4; ++r) {
                all[r] = Get<TH1>(*pseudo, cell.Name(regions[r]));
                signal[r] = Get<TH1>(*pseudo, cell.Name(std::string(regions[r]) + "_signal"));
                background[r] = Get<TH1>(*pseudo, cell.Name(std::string(regions[r]) + "_background"));
                leak[r] = Get<TH1>(*sim, cell.Name(std::string(regions[r]) + "_signal"));
            }
            TH1 *truth_signal = Get<TH1>(*sim, cell.Name(truth_name)), *truth = Get<TH1>(*pseudo, cell.Name(truth_name));
            auto book = [&](const std::string &name, const std::string &title, const std::vector<double> &edges) {
                TH1D *h = new TH1D((name + "_" + c).c_str(), (cell.Title() + ";E_{T}^{#gamma} [GeV];" + title).c_str(), edges.size() - 1, edges.data());
                h->Sumw2();
                return h;
            };
            TH1D *prompt = book("h_prompt_abcd", "ABCD prompt yield S", pt);
            TH1D *purity_true = book("h_purity_true", "True purity S_{A}/A", pt), *purity_abcd = book("h_purity_abcd", "ABCD purity S/A", pt);
            TH1D *rbkg = book("h_rbkg", "R_{bkg} = A D / B C of the background", pt);
            TH1D *closure_prompt = book("h_closure_prompt", "ABCD S / true S_{A}", pt);
            TH1D *closure_correction = book("h_closure_correction", "True S_{A} #times bin-by-bin / truth", pt);
            TH1D *closure_bbb = book("h_closure_bbb", "Bin-by-bin / truth", pt);
            TH1D *closure_unfolded = iterations > 0 ? book("h_closure_unfolded", "Unfolded / truth", pt_truth) : nullptr;
            auto set = [](TH1D *h, int i, std::pair<double, double> v) { h->SetBinContent(i, v.first); h->SetBinError(i, v.second); };

            printf("== %s: closure in the inclusive simulation\n", cell.Title().c_str());
            printf("  ET bin    A          purity true  ABCD    R_bkg          S/S_true       correction     bin-by-bin\n");
            for (size_t i = 0; i + 1 < pt.size(); ++i) {
                const int b = all[0]->FindBin(0.5 * (pt[i] + pt[i + 1]));   // truth histograms share these edges
                const double a = all[0]->GetBinContent(b), sa = leak[0]->GetBinContent(b), true_s = signal[0]->GetBinContent(b), true_s_err = signal[0]->GetBinError(b);
                if (a <= 0 || sa <= 0 || true_s <= 0) continue;
                const PJ::Yield S = PJ::PromptYield(all[0], all[1], all[2], all[3], b, leak[1]->GetBinContent(b) / sa, leak[2]->GetBinContent(b) / sa, leak[3]->GetBinContent(b) / sa, rng);
                const int tb = truth->FindBin(0.5 * (pt[i] + pt[i + 1]));
                const double corr = truth_signal->GetBinContent(tb) / sa, t = truth->GetBinContent(tb), t_err = truth->GetBinError(tb);
                double r = 0, r_err = 0;
                if (background[1]->GetBinContent(b) > 0 && background[2]->GetBinContent(b) > 0 && background[0]->GetBinContent(b) > 0 && background[3]->GetBinContent(b) > 0) {
                    double rel2 = 0;
                    for (TH1 *h : background) rel2 += std::pow(h->GetBinError(b) / h->GetBinContent(b), 2);
                    r = background[0]->GetBinContent(b) * background[3]->GetBinContent(b) / (background[1]->GetBinContent(b) * background[2]->GetBinContent(b));
                    r_err = r * std::sqrt(rel2);
                }
                set(prompt, i + 1, {S.value, S.error});
                set(purity_true, i + 1, {true_s / a, true_s_err / a});
                set(purity_abcd, i + 1, {S.value / a, S.purity_error});
                set(rbkg, i + 1, {r, r_err});
                set(closure_prompt, i + 1, Over(S.value, S.error, true_s, true_s_err));
                set(closure_correction, i + 1, Over(true_s * corr, true_s_err * corr, t, t_err));
                set(closure_bbb, i + 1, Over(S.value * corr, S.error * corr, t, t_err));
                printf("  %4.0f-%-4.0f %9.3g  %6.3f      %6.3f  ", pt[i], pt[i + 1], a, true_s / a, S.value / a);
                for (TH1D *h : {rbkg, closure_prompt, closure_correction, closure_bbb}) printf("%5.3f+-%5.3f  ", h->GetBinContent(i + 1), h->GetBinError(i + 1));
                printf("\n");
            }
            if (closure_unfolded) {
                RooUnfoldBayes unfold(Get<RooUnfoldResponse>(*sim, cell.Name("response_matrix_full")), prompt, iterations);
                unfold.SetVerbose(0);
                const TH1 *unfolded = unfold.Hunfold();
                TH1 *in_range = Get<TH1>(*sim, cell.Name("h_truth_pT_in_range")), *selected = Get<TH1>(*sim, cell.Name("h_truth_pT_selected"));
                TEfficiency *eff_vertex = event_eff_from_mc ? Get<TEfficiency>(*sim, cell.CentName("eff_vertex")) : nullptr;
                printf("  unfolded / truth:");
                for (int j = 1; j <= unfolded->GetNbinsX(); ++j) {
                    if (pt_truth[j - 1] < pt.front() - 1e-6 || pt_truth[j] > pt.back() + 1e-6 || selected->GetBinContent(j) <= 0) continue;
                    const double eps = in_range->GetBinContent(j) / selected->GetBinContent(j) * (eff_vertex ? eff_vertex->GetEfficiency(j) : 1.);
                    if (eps <= 0) continue;
                    set(closure_unfolded, j, Over(unfolded->GetBinContent(j) / eps, unfolded->GetBinError(j) / eps, truth->GetBinContent(j), truth->GetBinError(j)));
                    printf("  %.0f-%.0f %.3f", pt_truth[j - 1], pt_truth[j], closure_unfolded->GetBinContent(j));
                }
                printf("\n");
            }
            out->cd();
            for (TH1D *h : {prompt, purity_true, purity_abcd, rbkg, closure_prompt, closure_correction, closure_bbb, closure_unfolded})
                if (h) h->Write();
        }
        out->Close();
        printf("written %s/closure_%s.root\n", directory.c_str(), variation.c_str());
    } catch (const std::exception &error) { PJ::Fail(error); }
}
