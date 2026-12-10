// The p+p reference of the Au+Au R_AA in other E_T bins (user, 2026-10-26: "use note's binning"): h_xsec_0 and h_xsec_unfolded_0
// of a PhotonXsec.C output re-integrated into new bins, so that the reference stays the cross section measured in its own bins
// (config_pj_pp_ppg12.yaml, PPG12's bins and purity fit). Each source bin keeps its integral and spreads it inside the bin as a
// power law in E_T with the local slope of its neighbours: a new bin made of whole source bins is their exact sum, a split
// source bin is shared smoothly. The statistical errors of the source bins add in quadrature with the shared fractions.
// xsec.pp_reference of the Au+Au configs then names the output.
//   root -l -b -q 'histmakers/RebinReference.C("<xsec.root>", "<output.root>", "15,17,19,21,23,25,35")'
#include <TFile.h>
#include <TH1D.h>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
// Integral of x^-n from a to b
double PowerIntegral(double n, double a, double b)
{
    if (std::fabs(n - 1) < 1e-9) return std::log(b / a);
    return (std::pow(b, 1 - n) - std::pow(a, 1 - n)) / (1 - n);
}
TH1D *Rebin(const TH1 *h, const std::vector<double> &edges, const std::string &name)
{
    const int n = h->GetNbinsX();
    std::vector<int> used;   // the source bins with a positive cross section
    for (int i = 1; i <= n; ++i)
        if (h->GetBinContent(i) > 0) used.push_back(i);
    if (used.size() < 2) throw std::runtime_error("fewer than two filled bins in " + std::string(h->GetName()));
    // local power-law slope of each used bin from its filled neighbours (one-sided at the ends)
    std::vector<double> slope(n + 2, 0.);
    for (size_t k = 0; k < used.size(); ++k) {
        const int lo = used[k == 0 ? 0 : k - 1], hi = used[k + 1 == used.size() ? k : k + 1];
        slope[used[k]] = -std::log(h->GetBinContent(hi) / h->GetBinContent(lo)) / std::log(h->GetBinCenter(hi) / h->GetBinCenter(lo));
    }
    TH1D *out = new TH1D(name.c_str(), h->GetTitle(), edges.size() - 1, edges.data());
    out->SetDirectory(nullptr);
    out->GetXaxis()->SetTitle(h->GetXaxis()->GetTitle());
    out->GetYaxis()->SetTitle(h->GetYaxis()->GetTitle());
    for (size_t j = 0; j + 1 < edges.size(); ++j) {
        const double a = edges[j], b = edges[j + 1];
        if (a < h->GetBinLowEdge(used.front()) - 1e-9 || b > h->GetXaxis()->GetBinUpEdge(used.back()) + 1e-9)
            throw std::runtime_error(Form("%g-%g GeV lies outside the filled range of %s", a, b, h->GetName()));
        double sum = 0, err2 = 0;
        for (int i : used) {
            const double lo = h->GetBinLowEdge(i), hi = h->GetXaxis()->GetBinUpEdge(i);
            const double x1 = std::max(a, lo), x2 = std::min(b, hi);
            if (x2 <= x1) continue;
            const double share = PowerIntegral(slope[i], x1, x2) / PowerIntegral(slope[i], lo, hi);
            sum += h->GetBinContent(i) * (hi - lo) * share;
            err2 += std::pow(h->GetBinError(i) * (hi - lo) * share, 2);
        }
        out->SetBinContent(j + 1, sum / (b - a));
        out->SetBinError(j + 1, std::sqrt(err2) / (b - a));
    }
    return out;
}
}   // namespace

void RebinReference(const std::string &input, const std::string &output, const std::string &edge_list)
{
    try {
        std::vector<double> edges;
        std::stringstream s(edge_list);
        for (std::string item; std::getline(s, item, ',');) edges.push_back(std::stod(item));
        for (size_t j = 1; j < edges.size(); ++j)
            if (!(edges[j] > edges[j - 1])) throw std::runtime_error("bin edges must ascend");
        std::unique_ptr<TFile> in(TFile::Open(input.c_str()));
        if (!in || in->IsZombie()) throw std::runtime_error("cannot open " + input);
        TFile out(output.c_str(), "CREATE");
        if (out.IsZombie()) throw std::runtime_error("cannot create " + output + " (it may exist already)");
        for (const char *name : {"h_xsec_0", "h_xsec_unfolded_0"}) {
            const TH1 *h = dynamic_cast<const TH1 *>(in->Get(name));
            if (!h) throw std::runtime_error(std::string("no ") + name + " in " + input);
            TH1D *r = Rebin(h, edges, name);
            out.cd();
            r->Write();
            printf("%s:", name);
            for (int j = 1; j <= r->GetNbinsX(); ++j) printf("  %g-%g %.4g +- %.2g", r->GetBinLowEdge(j), r->GetXaxis()->GetBinUpEdge(j), r->GetBinContent(j), r->GetBinError(j));
            printf("\n");
        }
        TNamed("rebin_reference_source", std::filesystem::absolute(input).lexically_normal().c_str()).Write();
        out.Close();
        printf("wrote %s\n", output.c_str());
    } catch (const std::exception &error) {
        fprintf(stderr, "RebinReference: %s\n", error.what());
        gSystem->Exit(1);
    }
}
