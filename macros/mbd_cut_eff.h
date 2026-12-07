// mbd_cut_eff.h: Au+Au MB event-selection efficiency vs centrality (supplied by the user, 2026-12-02).
// Run 76546: fraction of GL1 bit-14 triggered events that get a centrality (all cuts), in centrality percentile bins.
// compute_raa.C divides the Au+Au yield of class c by the class average (width-weighted: equal events per
// percentile), i.e. N_evt(c) -> N_evt(c) * eps_evsel(c).
#pragma once

namespace mbdcut {
const int nCentBins = 12;
const double centBinEdges[nCentBins + 1] = {0, 5, 10, 20, 30, 40, 50, 60, 70, 80, 90, 92, 100};
const double mbdCutEff[nCentBins]        = {0.904, 0.896, 0.885, 0.873, 0.864, 0.857, 0.852, 0.850, 0.836, 0.738, 0.320, 0.000};
const double mbdCutEffTotal = 0.816;  // 9,725,089 / 11,923,963

// percentile-width-weighted mean over [lo, hi)
inline double classEff(double lo, double hi) {
  double s = 0, w = 0;
  for (int i = 0; i < nCentBins; i++) {
    const double a = std::max(lo, centBinEdges[i]), b = std::min(hi, centBinEdges[i + 1]);
    if (b > a) s += (b - a) * mbdCutEff[i], w += b - a;
  }
  return w > 0 ? s / w : 0;
}

// Percentile range that bit-14 events populate, in units of a uniform density: if bit-14 events are uniform in
// percentile (the density below 92% is flat by construction of the calibration), the fraction of them that pass is
// sum_i width_i * eff_i / coverage = mbdCutEffTotal  ->  coverage = sum_i width_i * eff_i / mbdCutEffTotal (~94.6).
inline double coverage() {
  double s = 0;
  for (int i = 0; i < nCentBins; i++) s += (centBinEdges[i + 1] - centBinEdges[i]) * mbdCutEff[i];
  return s / mbdCutEffTotal;
}
}  // namespace mbdcut
