// Binning.h — the E_T bins of the analysis, the same for Au+Au and p+p so that R_AA divides like by like.
//   reco  : photon E_T of the candidates (ABCD counts, purity, bin-by-bin yield)      15 17 19 21 23 25 27 31 34 GeV
//   truth : truth photon p_T of the unfolding; 0-13 and 34-1000 GeV catch migrations   0 13 15 ... 31 34 1000 GeV
//   reported range of the results: 17-31 GeV
#ifndef ISOPHOTON_BINNING_H
#define ISOPHOTON_BINNING_H

#include <vector>

namespace bins {
inline const std::vector<double>& reco()
{
  static const std::vector<double> v = {15, 17, 19, 21, 23, 25, 27, 31, 34};
  return v;
}
inline const std::vector<double>& truth()
{
  static const std::vector<double> v = {0, 13, 15, 17, 19, 21, 23, 25, 27, 31, 34, 1000};
  return v;
}
constexpr double kReportLo = 17, kReportHi = 31;
}  // namespace bins

#endif
