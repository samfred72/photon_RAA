// The hot and cold tower scan of PPG12 (efficiencytool/make_tower_masks.C) on the tower maps of EvtCharacter.C.
// The photons of one selection level with et_min <= ET < et_max, summed over centrality and vertex classes, are counted
// per centre tower. In each band of two eta rows the 256 per-phi counts give a mean and spread with PPG12's iterative
// 3 sigma clip, and a phi bin more than z_max spreads above the mean (hot) or below it (cold) is flagged in both rows
// of the band. PPG12 flags the cold side only, z < -2. Bands with fewer than 10 photons are skipped, as in PPG12.
//
//   root -l -b -q 'histmakers/MakeTowerMask.C("<events_data_<var_type>.root>", "common", 9, "<out stem>")'
//
// writes <out stem>.txt, one "ieta iphi" per flagged tower (photonjet.tower_mask_list), and <out stem>.root with the
// summed map, the z value of every band and phi bin, and the mask (+1 hot, -1 cold).
#include <TFile.h>
#include <TH2D.h>
#include <TH2I.h>
#include <TH3D.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

// PPG12's fit_gauss_3sigma: mean and spread of the values, refined three times on the values within 3 spreads.
std::pair<double, double> ClippedMeanSpread(const std::vector<double> &x)
{
    double mean = 0, sigma = 0;
    for (double v : x) mean += v;
    mean /= x.size();
    for (double v : x) sigma += (v - mean) * (v - mean);
    sigma = std::sqrt(sigma / x.size());
    for (int it = 0; it < 3; ++it) {
        double sum = 0, sum2 = 0;
        int n = 0;
        for (double v : x)
            if (std::fabs(v - mean) < 3.0 * sigma) { sum += v; ++n; }
        if (n == 0) break;
        mean = sum / n;
        for (double v : x)
            if (std::fabs(v - mean) < 3.0 * sigma) sum2 += (v - mean) * (v - mean);
        sigma = std::sqrt(sum2 / n);
    }
    return {mean, sigma};
}

void MakeTowerMask(const char *events_file, const char *level, double et_min, const char *out_stem, double z_max = 2.0,
                   double et_max = 1e9)
{
    const int n_eta = 96, n_phi = 256, eta_group = 2;
    TFile input(events_file);
    if (input.IsZombie()) throw std::runtime_error(std::string("cannot open ") + events_file);

    /////////////////////////////////////
    // Photons per centre tower: the level, et_min <= ET < et_max, every centrality and vertex class
    /////////////////////////////////////
    TH2D counts("h_tower_counts", Form("Photons, %s, %g <= E_{T} < %g GeV;Cluster i#eta (tower);Cluster i#phi (tower)", level, et_min, et_max),
                n_eta, -0.5, n_eta - 0.5, n_phi, -0.5, n_phi - 0.5);
    int n_maps = 0;
    for (int c = 0; input.Get(Form("h_tower_%s_cent%d_vtx0", level, c)); ++c) {
        for (int v = 0; v < 2; ++v) {
            TH3D *map = (TH3D *)input.Get(Form("h_tower_%s_cent%d_vtx%d", level, c, v));
            const TAxis *et = map->GetZaxis();
            const int lo = et->FindBin(et_min + 1e-6), hi = et_max > et->GetXmax() ? et->GetNbins() + 1 : et->FindBin(et_max - 1e-6);
            if (std::fabs(et->GetBinLowEdge(lo) - et_min) > 1e-6 || (hi <= et->GetNbins() && std::fabs(et->GetBinUpEdge(hi) - et_max) > 1e-6))
                throw std::runtime_error("et_min and et_max must be edges of the ET axis of the tower maps");
            for (int ix = 1; ix <= n_eta; ++ix)
                for (int iy = 1; iy <= n_phi; ++iy)
                    for (int iz = lo; iz <= hi; ++iz) counts.AddBinContent(counts.GetBin(ix, iy), map->GetBinContent(ix, iy, iz));
            ++n_maps;
        }
    }
    if (n_maps == 0) throw std::runtime_error(std::string("no h_tower_") + level + "_cent*_vtx* maps in " + events_file);
    counts.SetEntries(counts.Integral());   // AddBinContent does not count entries, and an entry-less map is drawn empty

    /////////////////////////////////////
    // Per band of two eta rows: z of every phi bin against the band's clipped mean and spread
    /////////////////////////////////////
    TH2D zvalues("h_tower_z", Form("z of the band count, %s;Band of two i#eta rows;Cluster i#phi (tower)", level),
                 n_eta / eta_group, -0.5, n_eta / eta_group - 0.5, n_phi, -0.5, n_phi - 0.5);
    TH2I mask("h_tower_mask", Form("Tower mask, %s, |z| > %g (+1 hot, -1 cold);Cluster i#eta (tower);Cluster i#phi (tower)", level, z_max),
              n_eta, -0.5, n_eta - 0.5, n_phi, -0.5, n_phi - 0.5);
    std::vector<std::tuple<double, int, int>> flagged;   // z, band, iphi
    for (int b = 0; b < n_eta / eta_group; ++b) {
        std::vector<double> band(n_phi, 0.0);
        for (int de = 0; de < eta_group; ++de)
            for (int iy = 0; iy < n_phi; ++iy) band[iy] += counts.GetBinContent(b * eta_group + de + 1, iy + 1);
        double sum = 0;
        for (double v : band) sum += v;
        if (sum < 10) continue;
        const auto [mean, sigma] = ClippedMeanSpread(band);
        if (sigma <= 0) continue;
        for (int iy = 0; iy < n_phi; ++iy) {
            const double z = (band[iy] - mean) / sigma;
            zvalues.SetBinContent(b + 1, iy + 1, z);
            if (std::fabs(z) <= z_max) continue;
            flagged.push_back({z, b, iy});
            for (int de = 0; de < eta_group; ++de) mask.SetBinContent(b * eta_group + de + 1, iy + 1, z > 0 ? 1 : -1);
        }
    }

    /////////////////////////////////////
    // Outputs
    /////////////////////////////////////
    int n_hot = 0, n_cold = 0;
    double in_hot = 0, in_cold = 0;
    for (int ix = 1; ix <= n_eta; ++ix)
        for (int iy = 1; iy <= n_phi; ++iy) {
            const int m = mask.GetBinContent(ix, iy);
            if (m > 0) { ++n_hot; in_hot += counts.GetBinContent(ix, iy); }
            if (m < 0) { ++n_cold; in_cold += counts.GetBinContent(ix, iy); }
        }
    const double total = counts.Integral();
    FILE *list = std::fopen(Form("%s.txt", out_stem), "w");
    std::fprintf(list, "# MakeTowerMask.C: %s, level %s, %g <= E_T < %g GeV, |z| > %g in bands of two eta rows\n", events_file, level, et_min, et_max, z_max);
    std::fprintf(list, "# %d hot and %d cold towers of %d, holding %.4f and %.4f of the %.0f photons\n", n_hot, n_cold, n_eta * n_phi,
                 in_hot / total, in_cold / total, total);
    for (int ix = 1; ix <= n_eta; ++ix)
        for (int iy = 1; iy <= n_phi; ++iy) {
            const int m = mask.GetBinContent(ix, iy);
            if (m) std::fprintf(list, "%d %d # %s, z = %.1f\n", ix - 1, iy - 1, m > 0 ? "hot" : "cold", zvalues.GetBinContent((ix - 1) / eta_group + 1, iy));
        }
    std::fclose(list);
    TFile output(Form("%s.root", out_stem), "RECREATE");
    counts.Write();
    zvalues.Write();
    mask.Write();
    output.Close();

    std::printf("%s, %g <= E_T < %g GeV: %.0f photons, %d hot towers (%.4f of them), %d cold towers (%.4f)\n", level, et_min, et_max, total,
                n_hot, in_hot / total, n_cold, in_cold / total);
    std::sort(flagged.begin(), flagged.end(), [](const auto &a, const auto &b) { return std::fabs(std::get<0>(a)) > std::fabs(std::get<0>(b)); });
    std::printf("largest |z| (band rows ieta, iphi: z, band count):\n");
    for (size_t i = 0; i < flagged.size() && i < 15; ++i) {
        const auto [z, b, iy] = flagged[i];
        const double n = counts.GetBinContent(b * eta_group + 1, iy + 1) + counts.GetBinContent(b * eta_group + 2, iy + 1);
        std::printf("  (%d-%d, %d): z = %.1f, %.0f photons\n", b * eta_group, b * eta_group + 1, iy, z, n);
    }
    std::printf("wrote %s.txt and %s.root\n", out_stem, out_stem);
}
