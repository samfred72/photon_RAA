// WpVariants.h — working-point variations of the photon ID and the isolation, shared by data/step1_raw_counts.C and
// sim/step7_fill.C (variants = 1).
//
// Lines from the analysis' selection variations (selection_variations.yaml, prescriptions auau_tight60/80 and
// auau_iso70/90; lines in selection_variations/auau_pass_lines.json, PhotonJetWorkingPointLinesV1), each
// intercept + slope * c with c = cent_value (centrality percent, the producer's coordinate):
//   bdt60  0.7878400773821884 + 0.0008914194639945061 c      isolation70  1.726993718566947 - 0.010849579302572599 c
//   bdt70  0.7271262500094734 + 0.0011585440145489856 c      isolation80  3.059196113029283 - 0.02356487430593699  c
//   bdt80  0.632344067109779  + 0.0016043684170035637 c      isolation90  5.055510312973271 - 0.04291948901038252  c
// The reference lines of that table (bdt70, isolation80) are not exactly the lines of the trees' classes
// (pho_id_class: 0.6927 + 0.00105 c; pho_iso_class: 3.2191 - 0.02459 c), so each variation is compared with REF,
// a run with the table's own reference lines, not with the nominal (classes):
//   REF : tight bdt70, isolation80        T60 : bdt60, isolation80      T80 : bdt80, isolation80
//   I70 : bdt70, isolation70              I90 : bdt70, isolation90
// Fixed in all variants: non-tight = 0.1 < BDT < bdt80 line and not tight (the trees' class 1, auau_non_tight_lower
// 0.1 and the 80 % upper line); non-isolated = cone > isolation line + 0.8 GeV (sideband gap 0.8).
// Isolation variable: the R = 0.3 SUB1 cone sum (isow_cone_sum at the R = 0.3 index of meta/constants), the variable
// of pho_iso_class (Study 2: 100 % agreement with the class).

#pragma once

#include <TFile.h>
#include <TObjString.h>
#include <TTree.h>

#include <cmath>
#include <cstring>
#include <iostream>
#include <memory>
#include <string>
#include <vector>

#include "MetaJson.h"

namespace wpv {

struct Line { double a, b; double at(double c) const { return a + b * c; } };
const Line kBdt60{0.7878400773821884, 0.0008914194639945061};
const Line kBdt70{0.7271262500094734, 0.0011585440145489856};
const Line kBdt80{0.632344067109779, 0.0016043684170035637};
const Line kIso70{1.726993718566947, -0.010849579302572599};
const Line kIso80{3.059196113029283, -0.02356487430593699};
const Line kIso90{5.055510312973271, -0.04291948901038252};
const double kNonTightLow = 0.1, kNonIsoGap = 0.8, kCone = 0.3;

struct Variant { const char* name; Line tight; Line iso; };
inline const std::vector<Variant>& variants()
{
  static const std::vector<Variant> v = {{"REF", kBdt70, kIso80}, {"T60", kBdt60, kIso80}, {"T80", kBdt80, kIso80},
                                         {"I70", kBdt70, kIso70}, {"I90", kBdt70, kIso90}};
  return v;
}

// ID: 1 tight, 0 non-tight, -1 neither (no finite score, or between the non-tight upper line and the tight line)
inline int idOf(const Variant& v, double bdt, double c)
{
  if (!std::isfinite(bdt)) return -1;
  if (bdt > v.tight.at(c)) return 1;
  if (bdt > kNonTightLow && bdt < kBdt80.at(c)) return 0;
  return -1;
}
// isolation: 1 isolated, 0 non-isolated, -1 gap or no finite cone sum
inline int isoOf(const Variant& v, double cone, double c)
{
  if (!std::isfinite(cone)) return -1;
  const double cut = v.iso.at(c);
  if (cone < cut) return 1;
  if (cone > cut + kNonIsoGap) return 0;
  return -1;
}
// ABCD region of a candidate that passed the common cuts: 0 A, 1 B, 2 C, 3 D, -1 none
inline int regionOf(const Variant& v, double bdt, double cone, double c)
{
  const int id = idOf(v, bdt, c), iso = isoOf(v, cone, c);
  if (id < 0 || iso < 0) return -1;
  return id == 1 ? (iso == 1 ? 0 : 1) : (iso == 1 ? 2 : 3);
}

// index of the R = 0.3 cone, read from every file (files without the radius list are skipped and counted);
// -1 if no file has it, -2 if two files disagree
inline int coneIndex(const std::vector<std::string>& files)
{
  int at = -1, noList = 0;
  for (const auto& fname : files) {
    std::unique_ptr<TFile> f(TFile::Open(fname.c_str()));
    if (!f || f->IsZombie()) continue;
    int here = -1;
    if (auto* s = dynamic_cast<TObjString*>(f->Get("meta/constants"))) {
      const auto radii = metajson::array(s->GetString().Data(), "isolationWitnesses.radius");
      for (size_t k = 0; k < radii.size(); ++k) if (std::fabs(radii[k] - kCone) < 1e-6) here = (int)k;
    }
    if (here < 0) { ++noList; continue; }
    if (at < 0) at = here;
    else if (here != at) { std::cout << "ERROR: R = 0.3 cone at index " << here << " in " << fname << ", " << at << " before\n"; return -2; }
  }
  // version 2 (2026-11-17): a list where NO file has the radius list (17 v3 runs, e.g. 69670-69672) uses index 0, the
  // index of the R = 0.3 cone in every file that has the list (Study 2), instead of stopping the run
  if (at == -1) {
    std::cout << "WARNING: no file of this list has the radius list; using the R = 0.3 cone at index 0 (as in all other files)\n";
    at = 0;
  }
  std::cout << "Working-point variants: R = 0.3 cone at index " << at << " (" << noList << " of " << files.size()
            << " files without the radius list)\n";
  return at;
}

}  // namespace wpv
