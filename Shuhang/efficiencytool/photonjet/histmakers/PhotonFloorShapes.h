// Photon-ID inputs recomputed from a photon's stored cells (cell_* branches: the 7x7 grid around the stored centre tower
// plus the member towers outside it) for a tower floor, and the photon-ID score of a TMVA RBDT model on them
// (photonjet.floor_score_gev, floor_score_model). The shapes follow the producer's PhotonClusterBuilder::
// calculate_shower_shapes (moments over the member towers inside the grid, sums over the grid, calibrated energies of
// good towers) and RawClusterv1::get_shower_shapes (centre of gravity and E_T1-E_T4 from all member towers' cluster
// values), each tower counted only above the floor. At 70 MeV (the clusterizer's threshold) they equal the stored H70
// view, at 0 the H0 view. scripts/floor_id.py holds the same computation for the training and the working points.
#pragma once
#include <TMVA/RBDT.hxx>
#include <cmath>
#include <limits>
#include <map>
#include <memory>
#include <string>
#include <vector>

namespace PJ {
struct ShowerCell
{
    int ieta = 0, iphi = 0;
    double e = 0;       // calibrated tower energy (cell_e)
    double raw = 0;     // the tower's value in the cluster (cell_rawcluster_value)
    bool owned = false; // member tower of the cluster (cell_rawcluster_owned)
    bool good = false;  // good tower (cell_is_good)
};
struct FloorShapes
{
    bool valid = false;
    double weta = 0, wphi = 0, weta33 = 0, wphi33 = 0, e11e33 = 0, e32e35 = 0, et1 = 0, et2 = 0, et3 = 0, et4 = 0;
    int nmember = 0;    // member towers above the floor
};

// Tower-index difference a - b in phi, wrapped into [-128, 128] of the 256 EMCal phi bins.
inline double WrapTowerPhi(double d)
{
    if (d > 128) d -= 256;
    if (d < -128) d += 256;
    return d;
}

// grid_eta, grid_phi: the centre tower of the stored 7x7 grid (shv_center_eta_index, shv_center_phi_index of H70).
inline FloorShapes ShapesAtFloor(const std::vector<ShowerCell> &cells, double floor, int grid_eta, int grid_phi)
{
    const double nan = std::numeric_limits<double>::quiet_NaN();
    FloorShapes s;
    // Centre of gravity of the member towers above the floor, relative to the highest member tower (the first in
    // cell order when two are equal).
    int k = -1;
    double best = 0;
    for (size_t i = 0; i < cells.size(); ++i)
        if (cells[i].owned && cells[i].raw > best) { best = cells[i].raw; k = static_cast<int>(i); }
    if (k < 0) return s;
    const double eta0 = cells[k].ieta, phi0 = cells[k].iphi;
    double tot = 0, sum_e = 0, sum_p = 0;
    for (const ShowerCell &c : cells)
        if (c.owned && c.raw > floor) {
            tot += c.raw;
            sum_e += c.raw * (c.ieta - eta0);
            sum_p += c.raw * WrapTowerPhi(c.iphi - phi0);
            ++s.nmember;
        }
    if (tot <= 0) return s;
    const double d1e = sum_e / tot, d1p = sum_p / tot;
    const double ce = std::floor(d1e + 0.5), cp = std::floor(d1p + 0.5);
    const double se = (d1e - ce < 0) ? -1 : 1, sp = (d1p - cp < 0) ? -1 : 1;
    auto tower = [&](double de, double dp) {
        double sum = 0;
        for (const ShowerCell &c : cells)
            if (c.owned && c.raw > floor && c.ieta - eta0 == de && WrapTowerPhi(c.iphi - phi0) == dp) sum += c.raw;
        return sum;
    };
    const double e1 = tower(ce, cp), e2 = tower(ce, cp + sp), e3 = tower(ce + se, cp + sp), e4 = tower(ce + se, cp);
    s.et1 = (e1 + e2 + e3 + e4) / tot;
    s.et2 = (e1 + e2 - e3 - e4) / tot;
    s.et3 = (e1 - e2 - e3 + e4) / tot;
    s.et4 = e3 / tot;
    // Widths and energy ratios: calibrated energies of the good towers above the floor, centre tower floor(cog + 0.5).
    const double avg_e = d1e + eta0 + 0.5, avg_p = d1p + phi0 + 0.5;
    const double max_e = std::floor(avg_e), max_p = std::floor(avg_p);
    const double signphi = (avg_p - std::floor(avg_p)) > 0.5 ? 1 : -1;
    double den = 0, w_eta = 0, w_phi = 0, den33 = 0, w_eta33 = 0, w_phi33 = 0, e11 = 0, e33 = 0, e35 = 0, e32 = 0;
    for (const ShowerCell &c : cells) {
        if (std::abs(c.ieta - grid_eta) > 3 || std::fabs(WrapTowerPhi(c.iphi - grid_phi)) > 3) continue;   // members outside the grid
        const double E = (c.good && c.e > floor) ? c.e : 0;
        const double di = c.ieta - max_e, dj = WrapTowerPhi(c.iphi - max_p);
        const double fe = c.ieta - (avg_e - 0.5), fp = WrapTowerPhi(c.iphi - phi0) - (avg_p - 0.5 - phi0);
        const bool centre = di == 0 && dj == 0, in33 = std::fabs(di) <= 1 && std::fabs(dj) <= 1;
        if (c.owned) {
            den += E;
            if (!centre) { w_eta += E * fe * fe; w_phi += E * fp * fp; }
            if (in33) {
                den33 += E;
                if (!centre) { w_eta33 += E * fe * fe; w_phi33 += E * fp * fp; }
            }
        }
        if (centre) e11 += E;
        if (in33) e33 += E;
        if (std::fabs(di) <= 1 && std::fabs(dj) <= 2) e35 += E;
        if (std::fabs(di) <= 1 && (dj == 0 || dj == signphi)) e32 += E;
    }
    if (den <= 0) return s;
    s.weta = w_eta / den;
    s.wphi = w_phi / den;
    s.weta33 = den33 > 0 ? w_eta33 / den33 : nan;
    s.wphi33 = den33 > 0 ? w_phi33 / den33 : nan;
    s.e11e33 = e33 > 0 ? e11 / e33 : nan;
    s.e32e35 = e35 > 0 ? e32 / e35 : nan;
    s.valid = true;
    return s;
}

// The photon-ID model's inputs, in the order of the frozen models: pp (PPG12 BaseV3E, 11 inputs) Et, weta, wphi,
// vertexz, eta, e11/e33, et1, et2, et3, et4, e32/e35; auau (THE-134, 14 inputs) adds weta33 and wphi33 after wphi and
// the centrality (cent_value) last. Et is the stored cluster E_T. NaN when an input is not finite, as the producer's
// unscored photons.
inline double FloorScore(const std::string &model, bool auau, const FloorShapes &s, double et, double eta, double vertex_z,
                         double cent_value)
{
    if (!s.valid) return std::numeric_limits<double>::quiet_NaN();
    std::vector<float> x = {float(et), float(s.weta), float(s.wphi)};
    if (auau) { x.push_back(float(s.weta33)); x.push_back(float(s.wphi33)); }
    for (double v : {vertex_z, eta, s.e11e33, s.et1, s.et2, s.et3, s.et4, s.e32e35}) x.push_back(float(v));
    if (auau) x.push_back(float(cent_value));
    for (float v : x)
        if (!std::isfinite(v)) return std::numeric_limits<double>::quiet_NaN();
    static std::map<std::string, std::unique_ptr<TMVA::Experimental::RBDT>> models;
    std::unique_ptr<TMVA::Experimental::RBDT> &bdt = models[model];
    if (!bdt) bdt = std::make_unique<TMVA::Experimental::RBDT>("myBDT", model);
    return bdt->Compute(x)[0];
}
} // namespace PJ
