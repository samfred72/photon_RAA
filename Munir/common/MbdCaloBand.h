// MbdCaloBand.h
// The MBD-calorimeter core band: an event passes when its total calorimeter energy E lies within mean +- 3.5 sigma of
// the band at its MBD charge Q, with mean and sigma cubic polynomials in Q/1000 and 0 <= Q < domainHigh.
// The band of each family (data, phosim = embedded photon simulation, jetsim = embedded jet simulation) is either the
// producer's frozen calibration (mbd_calo_cubic_20261020, MbdCaloCoreCut.h loadCalibration) or one family of the YAML
// written by calib/mbdcalo_derive.C.
// Used by data/step1_raw_counts.C, data/step3_fill.C, data/step4_fill.C, calib/cw_fill.C and sim/step7_fill.C.
#ifndef ISOPHOTON_MBDCALOBAND_H
#define ISOPHOTON_MBDCALOBAND_H

#include <cmath>
#include <fstream>
#include <sstream>
#include <string>

namespace mbdband {
struct Band { double mean[4], sigma[4], domainHigh; };

inline double pol3(const double* c, double x) { return c[0] + x * (c[1] + x * (c[2] + x * c[3])); }

inline bool pass(const Band& b, double Q, double E)
{
  if (!std::isfinite(Q) || !std::isfinite(E) || Q < 0 || Q >= b.domainHigh) return false;
  const double x = Q / 1000., mu = pol3(b.mean, x), s = pol3(b.sigma, x);
  return s > 0 && E >= mu - 3.5 * s && E <= mu + 3.5 * s;
}

// the producer's frozen bands
inline Band frozenData()
{
  return {{37.74396713, 422.12296297, 509.88784983, -147.54815561}, {17.49664184, 58.92212451, 56.44770643, -31.74978374}, 2120.};
}
inline Band frozenPhosim()
{
  return {{30.07645580, 591.17568846, 328.09305475, -78.92053693}, {18.33594272, 93.79209401, -7.17806247, -7.86362368}, 2120.};
}
inline Band frozenJetsim()
{
  return {{41.95544342, 597.35734209, 319.05521941, -75.23903719}, {25.91486124, 74.04522062, 12.02248690, -13.63297638}, 2120.};
}
inline Band frozen(bool sim, bool jet = false)
{
  if (!sim) return frozenData();
  return jet ? frozenJetsim() : frozenPhosim();
}

// one family of the YAML written by calib/mbdcalo_derive.C:  family: / mean: [..] / sigma: [..] / domain_high: x
inline bool readBand(const char* file, const std::string& family, Band& b)
{
  std::ifstream in(file);
  if (!in) return false;
  std::string line;
  bool inFam = false, gotM = false, gotS = false, gotD = false;
  auto parse4 = [](const std::string& l, double* v) {
    const size_t a = l.find('['), z = l.find(']');
    if (a == std::string::npos || z == std::string::npos) return false;
    std::string t = l.substr(a + 1, z - a - 1);
    for (char& ch : t) if (ch == ',') ch = ' ';
    std::istringstream ss(t);
    for (int i = 0; i < 4; ++i) if (!(ss >> v[i])) return false;
    return true;
  };
  while (std::getline(in, line)) {
    if (line.empty() || line[0] == '#') continue;
    if (line[0] != ' ') { inFam = (line.rfind(family + ":", 0) == 0); continue; }
    if (!inFam) continue;
    if (line.find("mean:") != std::string::npos) gotM = parse4(line, b.mean);
    else if (line.find("sigma:") != std::string::npos) gotS = parse4(line, b.sigma);
    else if (line.find("domain_high:") != std::string::npos) {
      b.domainHigh = std::stod(line.substr(line.find(':') + 1));
      gotD = true;
    }
  }
  return gotM && gotS && gotD;
}
}  // namespace mbdband

#endif
