// centrality.h: Au+Au centrality classes and run lists shared by histmaker.C, puritymaker.C and make_norm.C.
//
// Centrality: the trees' cent_value (skimTree mbd_centrality, exposure cent_value) is the official bin
// b = 1..N covering percentile [b-1, b); 0 (or NaN) is invalid. The percentile used here is x = b - 1, and class k
// holds lo[k] <= x < hi[k].
// Histogram/object suffix of class k: "_c<k>" (hpt0_c0 = region A in 0-10%). The class-integrated objects keep
// their old, unsuffixed names. p+p has no classes.

#ifndef PHOTON_RAA_CENTRALITY_H
#define PHOTON_RAA_CENTRALITY_H

#include <TString.h>
#include <cmath>
#include <fstream>
#include <set>
#include <string>

namespace centrality {

const int nclass = 5;
const int lo[nclass] = {0, 10, 30, 50, 0};
const int hi[nclass] = {10, 30, 50, 80, 80};

inline TString suffix(int k) { return Form("_c%d", k); }
inline TString label(int k) { return Form("%d-%d%%", lo[k], hi[k]); }

// percentile [b-1, b) lower edge from cent_value b; -1 if invalid
inline double percentile(double centValue) {
  return (std::isfinite(centValue) && centValue >= 1) ? centValue - 1 : -1;
}
inline bool inClass(int k, double pct) { return pct >= lo[k] && pct < hi[k]; }

// Run lists in macros/runlists (one run per line, '#' comments).
//   excluded_runs_auau.txt  nominal-analysis exclusions (release manifest: MBD-problem and vetoed runs)
//   unbiased_runs_auau.txt  the 145 runs whose stored MB sample is complete enough for MB fractions (qa_select_runs.C)
inline std::set<int> readRuns(const TString &file) {
  std::set<int> runs;
  std::ifstream in(file.Data());
  for (std::string l; std::getline(in, l);) {
    const size_t p = l.find_first_not_of(" \t");
    if (p == std::string::npos || l[p] == '#') continue;
    runs.insert(std::stoi(l.substr(p)));
  }
  return runs;
}

}  // namespace centrality

#endif
