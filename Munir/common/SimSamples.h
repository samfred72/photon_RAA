// SimSamples.h — which embedded-simulation sample a file belongs to, its per-event sample weight and the stitching
// range of its owning truth quantity, for every tree version (used by calib/cw_fill.C, calib/mbdcalo_fill.C and
// sim/step7_fill.C).
//
//   version 2 / version 3 (collaborator_v2/v3 auau_sim, run28_embedded<sample>): the weights of the PPG12
//     photonjet.sample_table, as before (UNVERIFIED absolute values; the PhotonJet20 / PhotonJet12 ratio 0.046480 agrees
//     with the version 4 generator bookkeeping, 0.046463).
//   version 4 (collaborator_v4 auau_sim, <sample>/CURRENT or <sample>/versions): weight = 1 / L [pb], L = summed
//     generator luminosity from gen_integral.C Version 2 (output/v4_genint/<sample>.txt, 2026-12-06):
//       PhotonJet12 0.000562369, PhotonJet20 2.61294e-05.
//     Stitching as version 3: photon samples owned by embdiag_stitch_photon_pt, 12-20 and >= 20 GeV.
//     The version 4 jet samples (Jet10, Jet20) are NOT set up yet: their stitching range is not known (version 3 used
//     12-21 / 21-31 / 31-41 / >= 41 GeV of the leading truth R = 0.4 jet for Jet12-40), so they are refused.
//   JEWEL samples (JewelPhotonJet10_cent...) are not used.
#ifndef SIM_SAMPLES_H
#define SIM_SAMPLES_H

#include <string>

namespace simsamp {
struct Sample {
  bool ok = false;   // known sample
  bool jet = false;  // jet sample (owned by the leading truth jet) or photon sample (owned by the stitch photon)
  double w = 0, lo = 0, hi = 0;
  std::string name;
};

inline Sample of(const std::string& path)
{
  Sample s;
  auto has = [&](const char* k) { return path.find(k) != std::string::npos; };
  auto set = [&](const char* n, bool jet, double w, double lo, double hi) { s = {true, jet, w, lo, hi, n}; };
  // version 2 / version 3
  if (has("embeddedPhoton12")) set("Photon12 (v2/v3)", false, 0.0002813937, 12, 20);
  else if (has("embeddedPhoton20")) set("Photon20 (v2/v3)", false, 1.307913e-05, 20, 1e9);
  else if (has("embeddedJet12")) set("Jet12 (v2/v3)", true, 1.371899e-01, 12, 21);
  else if (has("embeddedJet20")) set("Jet20 (v2/v3)", true, 5.910061e-03, 21, 31);
  else if (has("embeddedJet30")) set("Jet30 (v2/v3)", true, 2.554861e-04, 31, 41);
  else if (has("embeddedJet40")) set("Jet40 (v2/v3)", true, 1.389747e-05, 41, 1e9);
  // version 4 (the slashes keep JewelPhotonJet10_... out)
  else if (has("/PhotonJet12/")) set("PhotonJet12 (v4)", false, 0.000562369, 12, 20);
  else if (has("/PhotonJet20/")) set("PhotonJet20 (v4)", false, 2.61294e-05, 20, 1e9);
  else if (has("/Jet10/") || has("/Jet20/") || has("/Jet40/")) { s.ok = false; s.jet = true; s.name = "version 4 jet sample (not set up)"; }
  return s;
}

// a jet-sample file name of any version (for the macros that must not mix photon and jet files in one list)
inline bool isJetPath(const std::string& path)
{
  return path.find("embeddedJet") != std::string::npos || path.find("/Jet10/") != std::string::npos ||
         path.find("/Jet20/") != std::string::npos || path.find("/Jet40/") != std::string::npos;
}
}  // namespace simsamp

#endif
