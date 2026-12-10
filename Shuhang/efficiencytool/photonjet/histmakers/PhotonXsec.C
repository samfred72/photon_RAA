// Photon cross section (pp) or per-event yield, R_AA and R_CP (Au+Au) from the merged spectrum outputs of one
// config. In each centrality cell:
//   S      prompt-photon yield per reco ET bin of the ABCD method with signal leakage (PhotonJetABCD.h): A, B, C, D from
//          data, f_X = S_X / S_A from signal simulation, the background correlation R from xsec.rbkg (one value per
//          centrality class, e.g. fitted to R_bkg of PhotonClosure.C) or, with xsec.rbkg_file, per reco bin from
//          h_rbkg_<class> of that PhotonClosure.C output, else 1. In every system PPG12's per-bin purity
//          points (CalculatePhotonYield.C): the Gaussian core of toys, h_purity_toy and h_purity_toy_raw without leakage.
//          With xsec.purity_fit: pade, PPG12's purity treatment: the points fitted over the reco range with
//          ([0] + [1] x) / (1 + [2]^2 x), x errors of half a bin, and S = A P_fit with the statistical error of A only.
//          h_purity_fit holds the fit at the bin centres with its 68.3 % confidence band (PPG12's purity_fit_ci),
//          g_purity_fit_band the band on a fine grid. With xsec.purity_fit: pade_bounded, the same curves fitted with
//          their values at the two ends of the reco range as parameters limited to [0, 1] and the denominator slope
//          [2]^2 >= 0: the curve is monotonic, so it stays inside [0, 1] over the range, and it equals the pade fit
//          whenever that stays below 1 (PPG12 only clamps the evaluated purity at 1). xsec.purity_fit_error: -1 or 1
//          takes the fit minus or plus its 68.3 % confidence band in place of the fit (PPG12's fittingerror), for the
//          purity-fit variation.
//   bin-by-bin   S times fiducial truth photons over tight isolated signal candidates of the bin (signal simulation)
//   unfolded     S unfolded with analysis.unfold.resultit Bayesian iterations through the matched response, then
//                divided by the efficiency of what the unfolding gives back, tight isolated photons whose smeared ET
//                falls inside the reco range (h_truth_pT_in_range over the truth photons, times eff_vertex with
//                event_efficiency_from_mc). eff_all, which counts them at any ET, would leave the edge bins low.
//   normalization  pp: analysis.lumi [pb^-1]. Au+Au: N_evt = exposure / sigma_MB * sigma_inel * class width, the
//                  exposure summed from the data's h_exposure_run, times the class's xsec.vertex_fraction (the data's
//                  share of events inside a vertex cut narrower than the trees' 60 cm, default 1) and times
//                  xsec.minbias_efficiency (the share of the collisions that pass the minimum-bias classifier, one value
//                  or one per class, default 1: the exposure is a scaler count, so it holds the collisions the
//                  classifier drops, and the simulation does not model that loss), and per <T_AA> for
//                  R_AA against the pp output of this macro (xsec.pp_reference: h_xsec_0, h_xsec_unfolded_0) and R_CP
//                  against the most peripheral class. Each class's yield is divided by xsec.trigger_efficiency, one
//                  value or one per class.
//                  All classes together give h_raa_all: their photons over their summed N_evt <T_AA>, which is the
//                  luminosity times A^2 times the classes' share of binary collisions (0.999 for 0-80 %), so it is
//                  sigma_AA / (A^2 sigma_pp) and does not depend on how <T_AA> splits between the classes.
//   xsec.report_range [lo, hi]: reco edges. The reco bins below lo and above hi are the unfolding's under- and overflow
//                  bins: measured, in the purity fit and unfolded, but without a yield, R_AA or R_CP. Default the reco range.
// Intermediate steps are written too: h_prompt, h_purity(_raw), h_leak_B/C/D, h_correction, and of the unfolding
// h_unfolded (before the efficiency) and h_eff_unfold.
// Truth photons are counted in every event with xsec.event_efficiency_from_mc (the vertex and MBD efficiency from
// simulation), else in the selected events. Statistical errors: the data's from Gaussian toys of A, B, C, D, the
// simulation's from its bin errors. Writes <output.directory>/xsec_<var_type>.root and prints the tables.
#include <RooUnfoldResponse.h>
#include <RooUnfoldBayes.h>
#include "PhotonJetIO.h"
#include "PhotonJetABCD.h"
#include <TEfficiency.h>
#include <TGraphErrors.h>
#include <TRandom3.h>
#include <TVirtualFitter.h>
#include <numeric>

namespace {
template <class T> T *Get(TFile &file, const std::string &name)
{
    T *object = dynamic_cast<T *>(file.Get(name.c_str()));
    if (!object) throw std::runtime_error("missing " + name + " in " + file.GetName());
    return object;
}
// num / den in the bins where den has the same edges, errors added in quadrature: R_AA and R_CP.
TH1D *Ratio(const std::string &name, const TH1 *num, const TH1 *den)
{
    TH1D *r = (TH1D *)num->Clone(name.c_str());
    r->Reset();
    for (int i = 1; i <= num->GetNbinsX(); ++i) {
        const int b = den->GetXaxis()->FindFixBin(num->GetBinCenter(i));
        const double n = num->GetBinContent(i), d = den->GetBinContent(b);
        if (std::fabs(den->GetXaxis()->GetBinLowEdge(b) - num->GetXaxis()->GetBinLowEdge(i)) > 1e-6 ||
            std::fabs(den->GetXaxis()->GetBinUpEdge(b) - num->GetXaxis()->GetBinUpEdge(i)) > 1e-6 || n <= 0 || d <= 0) continue;
        r->SetBinContent(i, n / d);
        r->SetBinError(i, n / d * std::hypot(num->GetBinError(i) / n, den->GetBinError(b) / d));
    }
    return r;
}
void Print(const char *label, const TH1 *h, double lo, double hi)
{
    printf("  %-24s", label);
    for (int i = 1; i <= h->GetNbinsX(); ++i)
        if (h->GetBinLowEdge(i) >= lo - 1e-6 && h->GetXaxis()->GetBinUpEdge(i) <= hi + 1e-6 && h->GetBinContent(i) > 0)
            printf(" %.0f-%.0f %.3g+-%.2g", h->GetBinLowEdge(i), h->GetXaxis()->GetBinUpEdge(i), h->GetBinContent(i), h->GetBinError(i));
    printf("\n");
}
} // namespace

void PhotonXsec(const std::string &config_path)
{
    try {
        TH1::AddDirectory(false);
        const PJ::ConfigFile file = PJ::ReadConfigFile(config_path);
        const PJ::Config config = PJ::LoadConfig(file.yaml);
        const YAML::Node output = file.yaml["output"], xsec = file.yaml["xsec"];
        if (!xsec) throw std::runtime_error("the config needs an xsec block");
        const std::string directory = PJ::RequiredString(output, "directory"), variation = PJ::RequiredString(output, "var_type");
        // xsec.spectra_var_type: take the spectra of that variation, for a variation that changes only this step (xsec.rbkg).
        const std::string spectra = xsec["spectra_var_type"] ? xsec["spectra_var_type"].as<std::string>() : variation;
        auto spectrum = [&](const char *product) { return PJ::OpenRoot(directory + "/spectrum_" + product + "_" + spectra + ".root"); };
        // xsec.sim_signal_file: a signal simulation of another origin in place of the variation's own (ImportPPG12Simulation.C).
        std::unique_ptr<TFile> data = spectrum("data");
        std::unique_ptr<TFile> sim = xsec["sim_signal_file"] ? PJ::OpenRoot(xsec["sim_signal_file"].as<std::string>()) : spectrum("sim_signal");
        const bool auau = config.system == "auau";
        const PJ::BinLayout bins(config);
        // xsec.trigger_efficiency: one value, or one per centrality class
        const YAML::Node trigger = xsec["trigger_efficiency"];
        if (trigger.IsSequence() && trigger.size() != static_cast<size_t>(bins.nCentrality()))
            throw std::runtime_error("xsec.trigger_efficiency: one value or one per centrality class");
        // xsec.minbias_efficiency: one value, or one per centrality class, default 1
        const YAML::Node minbias = xsec["minbias_efficiency"];
        if (minbias && minbias.IsSequence() && minbias.size() != static_cast<size_t>(bins.nCentrality()))
            throw std::runtime_error("xsec.minbias_efficiency: one value or one per centrality class");
        const bool event_eff_from_mc = xsec["event_efficiency_from_mc"].as<int>(0);
        const int iterations = file.yaml["analysis"]["unfold"]["resultit"].as<int>(0);
        const std::vector<double> &pt = config.pT_bins, &pt_truth = config.pT_bins_truth;
        const std::vector<double> report = xsec["report_range"] ? xsec["report_range"].as<std::vector<double>>() : std::vector<double>{pt.front(), pt.back()};
        auto is_edge = [&](double x) { return std::any_of(pt.begin(), pt.end(), [&](double e) { return std::fabs(e - x) < 1e-6; }); };
        if (report.size() != 2 || !(report[0] < report[1]) || !is_edge(report[0]) || !is_edge(report[1]))
            throw std::runtime_error("xsec.report_range: two reco edges, low then high");
        auto reported = [&](double lo, double hi) { return lo > report[0] - 1e-6 && hi < report[1] + 1e-6; };
        const double exposure = auau ? Get<TH1>(*data, "h_exposure_run")->Integral(0, -1) : 0;
        std::unique_ptr<TFile> pp = auau ? PJ::OpenRoot(xsec["pp_reference"].as<std::string>()) : nullptr;
        // xsec.rbkg_file: R per reco bin from h_rbkg_<class> of a PhotonClosure.C output, in place of the constants of xsec.rbkg
        if (xsec["rbkg"] && xsec["rbkg_file"]) throw std::runtime_error("xsec.rbkg and xsec.rbkg_file exclude each other");
        std::unique_ptr<TFile> rbkg_file = xsec["rbkg_file"] ? PJ::OpenRoot(xsec["rbkg_file"].as<std::string>()) : nullptr;

        std::unique_ptr<TFile> out = PJ::OpenRoot(directory + "/xsec_" + variation + ".root", "RECREATE");
        TRandom3 rng(config.random_seed);
        std::vector<TH1D *> per_taa, per_taa_unfolded;   // Au+Au yields per <T_AA>, for R_CP
        std::vector<double> n_taa;                       // N_evt <T_AA> of each class, for all classes together
        for (int ic = 0; ic < bins.nCentrality(); ++ic) {
            const PJ::BinInfo cell = bins.cell(ic, 0);
            const std::string c = std::to_string(ic);
            TH1 *A = Get<TH1>(*data, cell.Name("h_tight_iso_cluster")), *B = Get<TH1>(*data, cell.Name("h_tight_noniso_cluster"));
            TH1 *C = Get<TH1>(*data, cell.Name("h_nontight_iso_cluster")), *D = Get<TH1>(*data, cell.Name("h_nontight_noniso_cluster"));
            TH1 *SA = Get<TH1>(*sim, cell.Name("h_tight_iso_cluster_signal")), *SB = Get<TH1>(*sim, cell.Name("h_tight_noniso_cluster_signal"));
            TH1 *SC = Get<TH1>(*sim, cell.Name("h_nontight_iso_cluster_signal")), *SD = Get<TH1>(*sim, cell.Name("h_nontight_noniso_cluster_signal"));
            TH1 *truth = Get<TH1>(*sim, cell.Name(event_eff_from_mc ? "h_truth_pT" : "h_truth_pT_selected"));
            const double rbkg = xsec["rbkg"] ? xsec["rbkg"][ic].as<double>() : 1.;
            std::vector<double> rbkg_bin(pt.size() - 1, rbkg);   // R of each reco bin
            if (rbkg_file) {
                TH1 *h = Get<TH1>(*rbkg_file, "h_rbkg_" + c);
                for (size_t i = 0; i + 1 < pt.size(); ++i) {
                    const int j = h->FindBin(0.5 * (pt[i] + pt[i + 1]));
                    if (std::fabs(h->GetXaxis()->GetBinLowEdge(j) - pt[i]) > 1e-6 || std::fabs(h->GetXaxis()->GetBinUpEdge(j) - pt[i + 1]) > 1e-6 ||
                        !(h->GetBinContent(j) > 0))
                        throw std::runtime_error(Form("xsec.rbkg_file: no R_bkg for %g-%g GeV in h_rbkg_%s", pt[i], pt[i + 1], c.c_str()));
                    rbkg_bin[i] = h->GetBinContent(j);
                }
            }
            const double eps_trig = (trigger.IsSequence() ? trigger[ic] : trigger).as<double>();
            double norm = file.yaml["analysis"]["lumi"].as<double>(0), taa = 0;   // pp: luminosity, Au+Au: events
            if (auau) {
                const double width = (config.centrality_bins[ic + 1] - config.centrality_bins[ic]) / 100.;
                norm = exposure / xsec["sigma_mb_b"].as<double>() * xsec["sigma_inel_b"].as<double>() * width;
                if (xsec["vertex_fraction"]) norm *= xsec["vertex_fraction"][ic].as<double>();
                if (minbias) norm *= (minbias.IsSequence() ? minbias[ic] : minbias).as<double>();
                taa = xsec["taa_per_mb"][ic].as<double>() * 1e-9;   // pb^-1
            }
            auto book = [&](const std::string &name, const std::string &title, const std::vector<double> &edges) {
                TH1D *h = new TH1D((name + "_" + c).c_str(), (cell.Title() + ";E_{T}^{#gamma} [GeV];" + title).c_str(), edges.size() - 1, edges.data());
                h->Sumw2();
                return h;
            };
            const std::string unit = auau ? "1/N_{evt} dN/dE_{T} [GeV^{-1}]" : "d#sigma/dE_{T} [pb/GeV]";
            TH1D *prompt = book("h_prompt", "Prompt photons (leakage-corrected ABCD)", pt);
            TH1D *purity_raw = book("h_purity_raw", "Raw ABCD purity", pt), *purity = book("h_purity", "Leakage-corrected purity", pt);
            TH1D *leak[3] = {book("h_leak_B", "f_{B}", pt), book("h_leak_C", "f_{C}", pt), book("h_leak_D", "f_{D}", pt)};
            TH1D *correction = book("h_correction", "Bin-by-bin correction", pt);
            TH1D *yield = book(auau ? "h_yield" : "h_xsec", unit, pt);
            TH1D *unfolded_yield = iterations > 0 ? book(auau ? "h_yield_unfolded" : "h_xsec_unfolded", unit, pt_truth) : nullptr;
            TH1D *unfolded_counts = iterations > 0 ? book("h_unfolded", "Unfolded prompt photons, before the efficiency", pt_truth) : nullptr;
            TH1D *eff_unfold = iterations > 0 ? book("h_eff_unfold", "Efficiency of the unfolded spectrum", pt_truth) : nullptr;

            const std::string rbkg_text = rbkg_file ? std::string("per bin from xsec.rbkg_file") : std::string(Form("%.3f", rbkg));
            printf("== %s: %s, R_bkg %s\n", cell.Title().c_str(), auau ? Form("N_evt %.4g, <T_AA> %.3f mb^-1", norm, taa * 1e9) : Form("L %.4f pb^-1", norm), rbkg_text.c_str());
            printf("  ET bin      A        purity raw  corr    f_B    f_C    f_D    bin-by-bin  %s (bin-by-bin)\n", auau ? "1/N dN/dET" : "dsigma/dET [pb/GeV]");
            for (size_t i = 0; i + 1 < pt.size(); ++i) {
                const int b = A->FindBin(0.5 * (pt[i] + pt[i + 1]));   // truth histograms share these edges
                const double a = A->GetBinContent(b), bb = B->GetBinContent(b), cc = C->GetBinContent(b), d = D->GetBinContent(b);
                const double sa = SA->GetBinContent(b);
                if (a <= 0 || sa <= 0) continue;
                const double fB = SB->GetBinContent(b) / sa, fC = SC->GetBinContent(b) / sa, fD = SD->GetBinContent(b) / sa;
                const PJ::Yield yield_abcd = PJ::PromptYield(A, B, C, D, b, fB, fC, fD, rng, rbkg_bin[i]);
                const double S = yield_abcd.value, S_err = yield_abcd.error;
                const int tb = truth->FindBin(0.5 * (pt[i] + pt[i + 1]));
                const double corr = truth->GetBinContent(tb) / sa;
                const double corr_rel = std::hypot(truth->GetBinError(tb) / truth->GetBinContent(tb), SA->GetBinError(b) / sa);
                const double value = S * corr / (norm * (pt[i + 1] - pt[i]) * eps_trig);

                prompt->SetBinContent(i + 1, S);
                prompt->SetBinError(i + 1, S_err);
                purity_raw->SetBinContent(i + 1, 1 - bb * cc / (a * d));
                if (bb > 0 && cc > 0 && d > 0)   // the statistical error of 1 - BC / AD from the four counts
                    purity_raw->SetBinError(i + 1, bb * cc / (a * d) * std::sqrt(std::pow(A->GetBinError(b) / a, 2) + std::pow(B->GetBinError(b) / bb, 2) +
                                                                       std::pow(C->GetBinError(b) / cc, 2) + std::pow(D->GetBinError(b) / d, 2)));
                purity->SetBinContent(i + 1, S / a);
                purity->SetBinError(i + 1, yield_abcd.purity_error);
                const double f[3] = {fB, fC, fD};
                for (int k = 0; k < 3; ++k) leak[k]->SetBinContent(i + 1, f[k]);
                correction->SetBinContent(i + 1, corr);
                correction->SetBinError(i + 1, corr * corr_rel);
                if (reported(pt[i], pt[i + 1])) {
                    yield->SetBinContent(i + 1, value);
                    yield->SetBinError(i + 1, value * std::hypot(S_err / S, corr_rel));
                }
                printf("  %4.0f-%-4.0f %9.0f  %6.3f    %6.3f  %6.3f %6.3f %6.3f  %8.3f    %10.4g +- %.2g\n", pt[i], pt[i + 1], a, 1 - bb * cc / (a * d), S / a,
                       fB, fC, fD, corr, value, yield->GetBinError(i + 1));
            }
            // PPG12's per-bin purity points in every system; with xsec.purity_fit their fit, then S = A P_fit in every reco bin with
            // candidates, also in a bin whose leakage-corrected purity is <= 0 and therefore has no point in the fit
            TH1D *purity_fit = nullptr, *purity_toy = nullptr, *purity_toy_raw = nullptr;
            TF1 *fit = nullptr;
            TGraphErrors *fit_band = nullptr;
            const std::string fit_form = xsec["purity_fit"] ? xsec["purity_fit"].as<std::string>() : "";
            if (!fit_form.empty() && fit_form != "pade" && fit_form != "pade_bounded") throw std::runtime_error("xsec.purity_fit: pade or pade_bounded");
            const int fit_error = xsec["purity_fit_error"].as<int>(0);
            if (std::abs(fit_error) > 1 || (fit_error != 0 && fit_form.empty())) throw std::runtime_error("xsec.purity_fit_error: -1 or 1, with xsec.purity_fit");
            {
                // Points as in CalculatePhotonYield.C: 20000 toys of A, B, C, D as Poisson effective counts N^2 / sum w^2
                // scaled back to N and of f_X Gaussian with its simulation error, then a Gaussian fitted to the toy
                // purity S / N_A between its mean - RMS and mean + 1.5 RMS: mean and sigma, with and without leakage.
                purity_toy = book("h_purity_toy", "Leakage-corrected purity, Gaussian core of the toys", pt);
                purity_toy_raw = book("h_purity_toy_raw", "Purity without leakage correction, Gaussian core of the toys", pt);
                TRandom3 toys(config.random_seed);
                TGraphErrors points;
                for (int i = 1; i <= purity->GetNbinsX(); ++i) {
                    if (purity->GetBinContent(i) <= 0) continue;
                    const int b = A->FindBin(purity->GetBinCenter(i));
                    const TH1 *region[4] = {A, B, C, D}, *leaking[3] = {SB, SC, SD};
                    double n[4], n_eff[4], f[3], f_err[3];
                    for (int r = 0; r < 4; ++r) {
                        n[r] = region[r]->GetBinContent(b);
                        const double e = region[r]->GetBinError(b);
                        n_eff[r] = e > 0 ? n[r] * n[r] / (e * e) : 0;
                    }
                    const double sa = SA->GetBinContent(b);
                    for (int r = 0; r < 3; ++r) {
                        const double x = leaking[r]->GetBinContent(b);
                        f[r] = x / sa;
                        f_err[r] = x > 0 ? f[r] * std::hypot(leaking[r]->GetBinError(b) / x, SA->GetBinError(b) / sa) : 0;
                    }
                    TH1D raw_toys("raw_toys", "", 1000, -1, 2), leak_toys("leak_toys", "", 1000, -1, 2);
                    for (int t = 0; t < 20000; ++t) {
                        double N[4], F[3];
                        for (int r = 0; r < 4; ++r) N[r] = n_eff[r] > 0 ? n[r] * toys.PoissonD(n_eff[r]) / n_eff[r] : 0;
                        for (int r = 0; r < 3; ++r) F[r] = toys.Gaus(f[r], f_err[r]);
                        if (N[0] <= 0) continue;
                        const double s0 = PJ::PromptYield(N[0], N[1], N[2], N[3], 0, 0, 0, rbkg_bin[i - 1]), s1 = PJ::PromptYield(N[0], N[1], N[2], N[3], F[0], F[1], F[2], rbkg_bin[i - 1]);
                        if (std::isfinite(s0)) raw_toys.Fill(s0 / N[0]);
                        if (std::isfinite(s1)) leak_toys.Fill(s1 / N[0]);
                    }
                    for (auto [h, out] : {std::pair{&raw_toys, purity_toy_raw}, std::pair{&leak_toys, purity_toy}}) {
                        const double lo = h->GetMean() - h->GetRMS(), hi = h->GetMean() + 1.5 * h->GetRMS();
                        TF1 core("core", "gaus", lo, hi);
                        h->Fit(&core, "REMQN", "", lo, hi);
                        // A region count of 0 in many toys (purity exactly 1 without leakage) makes the core collapse onto
                        // that spike: then the mean and RMS of the toys.
                        const bool collapsed = std::fabs(core.GetParameter(2)) < 2 * h->GetBinWidth(1);
                        out->SetBinContent(i, collapsed ? h->GetMean() : core.GetParameter(1));
                        out->SetBinError(i, collapsed ? h->GetRMS() : std::fabs(core.GetParameter(2)));
                    }
                    points.SetPoint(points.GetN(), purity->GetBinCenter(i), purity_toy->GetBinContent(i));
                    points.SetPointError(points.GetN() - 1, 0.5 * purity->GetBinWidth(i), purity_toy->GetBinError(i));
                }
                // The fit and its 68.3 % band, at the bin centres and on a fine grid for figures
                if (!fit_form.empty()) {
                    const double xl = pt.front(), xh = pt.back();
                    if (fit_form == "pade") {
                        fit = new TF1(("f_purity_fit_" + c).c_str(), "([0] + [1]*x) / (1 + [2]*[2]*x)", xl, xh);
                        fit->SetParameters(0.085956, 0.052318, -0.164694);   // PPG12's start values, away from the runaway minimum
                    } else {
                        // (a + b x) / (1 + [2]^2 x) through ([0] at xl) and ([1] at xh): a + b x = [0] (1 + [2]^2 xl) + b (x - xl)
                        // with b = ([1] (1 + [2]^2 xh) - [0] (1 + [2]^2 xl)) / (xh - xl).
                        const std::string q = "[2]*[2]";
                        const std::string a = Form("[0]*(1+%s*%.10g)", q.c_str(), xl), b = Form("([1]*(1+%s*%.10g) - %s)/(%.10g)", q.c_str(), xh, a.c_str(), xh - xl);
                        fit = new TF1(("f_purity_fit_" + c).c_str(), Form("(%s + %s*(x-%.10g)) / (1+%s*x)", a.c_str(), b.c_str(), xl, q.c_str()), xl, xh);
                        auto start = [&](int k) { return std::clamp(points.GetY()[k], 0.05, 0.98); };
                        fit->SetParameters(start(0), start(points.GetN() - 1), 0.164694);
                        fit->SetParLimits(0, 0., 1.);
                        fit->SetParLimits(1, 0., 1.);
                    }
                    for (int pass = 0; pass < 2; ++pass) points.Fit(fit, "REMNQ", "", xl, xh);
                    TGraphErrors band(purity->GetNbinsX());   // the band at every bin centre
                    for (int i = 1; i <= purity->GetNbinsX(); ++i) band.SetPoint(i - 1, purity->GetBinCenter(i), 0);
                    fit_band = new TGraphErrors(261);
                    fit_band->SetName(("g_purity_fit_band_" + c).c_str());
                    for (int k = 0; k < fit_band->GetN(); ++k) fit_band->SetPoint(k, pt.front() + k * (pt.back() - pt.front()) / (fit_band->GetN() - 1), 0);
                    TVirtualFitter::GetFitter()->GetConfidenceIntervals(&band, 0.683);
                    TVirtualFitter::GetFitter()->GetConfidenceIntervals(fit_band, 0.683);
                    purity_fit = book("h_purity_fit", "Fitted purity (68.3 % confidence band)", pt);
                    if (fit_form == "pade")
                        printf("  purity fit ([0] + [1] x) / (1 + [2]^2 x): %.5g, %.5g, %.5g, chi2/ndf %.1f/%d\n", fit->GetParameter(0), fit->GetParameter(1),
                               fit->GetParameter(2), fit->GetChisquare(), fit->GetNDF());
                    else
                        printf("  purity fit, bounded: P(%.0f) = %.5g, P(%.0f) = %.5g, [2] = %.5g, chi2/ndf %.1f/%d\n", xl, fit->GetParameter(0), xh, fit->GetParameter(1),
                               fit->GetParameter(2), fit->GetChisquare(), fit->GetNDF());
                    printf("  ET bin    purity per bin   toy core (no leak.)  toy core         fit             S = A P_fit   %s (bin-by-bin)\n",
                           auau ? "1/N dN/dET" : "dsigma/dET [pb/GeV]");
                    for (int i = 1; i <= purity->GetNbinsX(); ++i) {
                        const double x = purity->GetBinCenter(i);
                        const int b = A->FindBin(x);
                        if (A->GetBinContent(b) <= 0 || correction->GetBinContent(i) <= 0) continue;
                        // a signal fraction: clamped at 1 as in PPG12. With xsec.purity_fit_error the fit moved by its band.
                        const double p = std::min(fit->Eval(x) + fit_error * band.GetErrorY(i - 1), 1.), S = A->GetBinContent(b) * p, S_err = A->GetBinError(b) * p;
                        const double corr = correction->GetBinContent(i), corr_rel = correction->GetBinError(i) / corr;
                        const double value = S * corr / (norm * purity->GetBinWidth(i) * eps_trig);
                        purity_fit->SetBinContent(i, p);
                        purity_fit->SetBinError(i, band.GetErrorY(i - 1));
                        prompt->SetBinContent(i, S);
                        prompt->SetBinError(i, S_err);
                        if (reported(purity->GetBinLowEdge(i), purity->GetXaxis()->GetBinUpEdge(i))) {
                            yield->SetBinContent(i, value);
                            yield->SetBinError(i, value * std::hypot(S_err / S, corr_rel));
                        }
                        printf("  %4.0f-%-4.0f %6.3f+-%.3f   %6.3f+-%.3f       %6.3f+-%.3f   %6.3f+-%.3f   %9.1f      %10.4g +- %.2g\n", purity->GetBinLowEdge(i),
                               purity->GetXaxis()->GetBinUpEdge(i), purity->GetBinContent(i), purity->GetBinError(i), purity_toy_raw->GetBinContent(i),
                               purity_toy_raw->GetBinError(i), purity_toy->GetBinContent(i), purity_toy->GetBinError(i), p, band.GetErrorY(i - 1), S, value,
                               yield->GetBinError(i));
                    }
                }
            }
            if (unfolded_yield) {
                RooUnfoldBayes unfold(Get<RooUnfoldResponse>(*sim, cell.Name("response_matrix_full")), prompt, iterations);
                unfold.SetVerbose(0);
                const TH1 *unfolded = unfold.Hunfold();
                TH1 *in_range = Get<TH1>(*sim, cell.Name("h_truth_pT_in_range")), *selected = Get<TH1>(*sim, cell.Name("h_truth_pT_selected"));
                TEfficiency *eff_vertex = event_eff_from_mc ? Get<TEfficiency>(*sim, cell.CentName("eff_vertex")) : nullptr;
                for (int j = 1; j <= unfolded->GetNbinsX(); ++j) {
                    // Truth bins outside the reported range are the unfolding's buffers, not results.
                    if (!reported(pt_truth[j - 1], pt_truth[j]) || selected->GetBinContent(j) <= 0) continue;
                    const double eps = in_range->GetBinContent(j) / selected->GetBinContent(j) * (eff_vertex ? eff_vertex->GetEfficiency(j) : 1.);
                    if (unfolded->GetBinContent(j) <= 0 || eps <= 0) continue;
                    unfolded_counts->SetBinContent(j, unfolded->GetBinContent(j));
                    unfolded_counts->SetBinError(j, unfolded->GetBinError(j));
                    eff_unfold->SetBinContent(j, eps);
                    const double scale = 1 / (eps * norm * (pt_truth[j] - pt_truth[j - 1]) * eps_trig);
                    unfolded_yield->SetBinContent(j, unfolded->GetBinContent(j) * scale);
                    unfolded_yield->SetBinError(j, unfolded->GetBinError(j) * scale);
                }
                Print(Form("unfolded (%d iterations)", iterations), unfolded_yield, report[0], report[1]);
            }
            out->cd();
            for (TH1D *h : {prompt, purity_raw, purity, purity_toy_raw, purity_toy, purity_fit, leak[0], leak[1], leak[2], correction, yield, unfolded_counts,
                            eff_unfold, unfolded_yield})
                if (h) h->Write();
            if (fit) fit->Write();
            if (fit_band) fit_band->Write();
            if (!auau) continue;
            n_taa.push_back(norm * taa);
            // Au+Au: per <T_AA> [pb/GeV] and R_AA against the pp output of this macro.
            for (auto [h, ref, name] : {std::tuple{yield, "h_xsec_0", std::string("")}, std::tuple{unfolded_yield, "h_xsec_unfolded_0", std::string("_unfolded")}}) {
                if (!h) continue;
                TH1D *taa_scaled = (TH1D *)h->Clone(("h_yield_taa" + name + "_" + c).c_str());
                taa_scaled->Scale(1 / taa);
                TH1D *raa = Ratio("h_raa" + name + "_" + c, taa_scaled, Get<TH1>(*pp, ref));
                taa_scaled->Write();
                raa->Write();
                Print(("R_AA" + name).c_str(), raa, report[0], report[1]);
                (name.empty() ? per_taa : per_taa_unfolded).push_back(taa_scaled);
            }
        }
        if (auau) {
            printf("== All classes together\n");
            for (auto [hs, ref, name] : {std::tuple{&per_taa, "h_xsec_0", std::string("")}, std::tuple{&per_taa_unfolded, "h_xsec_unfolded_0", std::string("_unfolded")}}) {
                if (hs->empty()) continue;
                TH1D *all = (TH1D *)hs->front()->Clone(("h_yield_taa_all" + name).c_str());
                all->Reset();
                for (size_t ic = 0; ic < hs->size(); ++ic) all->Add((*hs)[ic], n_taa[ic]);
                all->Scale(1 / std::accumulate(n_taa.begin(), n_taa.end(), 0.));
                all->SetTitle(Form("%g-%g%%;E_{T}^{#gamma} [GeV];1/(N_{evt} #LTT_{AA}#GT) dN/dE_{T} [pb/GeV]", config.centrality_bins.front(), config.centrality_bins.back()));
                TH1D *raa = Ratio("h_raa_all" + name, all, Get<TH1>(*pp, ref));
                all->Write();
                raa->Write();
                Print(("R_AA" + name).c_str(), raa, report[0], report[1]);
            }
            const int peripheral = bins.nCentrality() - 1;
            printf("== R_CP against %s\n", bins.cell(peripheral, 0).Title().c_str());
            for (int ic = 0; ic < peripheral; ++ic)
                for (auto [hs, name] : {std::pair{&per_taa, std::string("")}, std::pair{&per_taa_unfolded, std::string("_unfolded")}}) {
                    if (hs->empty()) continue;
                    TH1D *rcp = Ratio("h_rcp" + name + "_" + std::to_string(ic), (*hs)[ic], (*hs)[peripheral]);
                    rcp->Write();
                    Print(Form("%s%s", bins.cell(ic, 0).Title().c_str(), name.c_str()), rcp, report[0], report[1]);
                }
        }
        out->Close();
        printf("written %s/xsec_%s.root\n", directory.c_str(), variation.c_str());
    } catch (const std::exception &error) { PJ::Fail(error); }
}
