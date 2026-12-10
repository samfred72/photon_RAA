// Fits the MBD-calorimeter band of each family with MbdCaloCoreCut.h derive() on the merged band inputs of MbdCaloBand.C
// (h_mbdcalo_qe) and writes the cubics as photonjet.mbd_calo_band_file. It prints, per family, the share of the input
// outside the new band and outside the frozen mbd_calo_cubic_20261020, both from bin centres (20 GeV x 20 charge bins).
// vertex_cut is the analysis.vertex_cut of the config that made the inputs: the band serves no wider window.
//   root -l -b -q 'histmakers/DeriveMbdCaloBand.C("data.root","phosim.root","jetsim.root","band.yaml",10.)'
#include "MbdCaloCoreCut.h"
#include <TFile.h>
#include <cstdio>

namespace {
double OutsideShare(const TH2 &h, const mbdcalo::Band &band)
{
    double all = 0, outside = 0;
    for (int x = 1; x <= h.GetNbinsX(); ++x)
        for (int y = 1; y <= h.GetNbinsY(); ++y) {
            const double n = h.GetBinContent(x, y);
            all += n;
            if (!band.pass(h.GetXaxis()->GetBinCenter(x), h.GetYaxis()->GetBinCenter(y))) outside += n;
        }
    return all > 0 ? outside / all : 0.;
}
} // namespace

void DeriveMbdCaloBand(const char *data, const char *phosim, const char *jetsim, const char *output, double vertex_cut = 10.)
{
    FILE *out = std::fopen(output, "w");
    if (!out) throw std::runtime_error(std::string("cannot write ") + output);
    std::fprintf(out, "# MBD-calorimeter core band (MbdCaloCoreCut.h derive(): Q/1000 cubics, mean +- 3.5 core sigma) fitted by\n");
    std::fprintf(out, "# DeriveMbdCaloBand.C on the h_mbdcalo_qe of MbdCaloBand.C: %s, %s, %s\n", data, phosim, jetsim);
    std::fprintf(out, "vertex_cut: %.17g  # the |z| window of the inputs [cm]\n", vertex_cut);
    const std::pair<const char *, const char *> families[] = {{"data", data}, {"phosim", phosim}, {"jetsim", jetsim}};
    for (const auto &[family, path] : families) {
        std::unique_ptr<TFile> file(TFile::Open(path));
        TH2 *h = file && !file->IsZombie() ? dynamic_cast<TH2 *>(file->Get("h_mbdcalo_qe")) : nullptr;
        if (!h) throw std::runtime_error(std::string("no h_mbdcalo_qe in ") + path);
        const mbdcalo::Band band = mbdcalo::derive(*h, family);
        const mbdcalo::Band frozen = mbdcalo::loadCalibration(family);
        std::fprintf(out, "%s:\n  events: %.0f\n  mean: [", family, h->GetEntries());
        for (int i = 0; i < 4; ++i) std::fprintf(out, "%s%.17g", i ? ", " : "", band.mean->GetParameter(i));
        std::fprintf(out, "]\n  sigma: [");
        for (int i = 0; i < 4; ++i) std::fprintf(out, "%s%.17g", i ? ", " : "", band.width->GetParameter(i));
        std::fprintf(out, "]\n  fit_low: %.17g\n  fit_high: %.17g\n  domain_high: %.17g\n", band.fitLow, band.fitHigh, band.domainHigh);
        std::printf("%s: %.0f events, outside the new band %.3f %%, outside the frozen band %.3f %% (bin centres)\n", family,
                    h->GetEntries(), 100 * OutsideShare(*h, band), 100 * OutsideShare(*h, frozen));
    }
    std::fclose(out);
}
