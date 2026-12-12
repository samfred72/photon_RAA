// TowerMask.h
// The EMCal tower mask: one "ieta iphi [# comment]" per masked tower; lines that are empty or start with '#' are
// skipped. A photon candidate is removed when the centre tower of its shower view is in the mask.
// The mask is derived with calib/mask_fill.C and calib/mask_derive.C.
#ifndef ISOPHOTON_TOWERMASK_H
#define ISOPHOTON_TOWERMASK_H

#include <fstream>
#include <set>
#include <sstream>
#include <string>
#include <utility>

namespace towermask {
using Mask = std::set<std::pair<int, int>>;

inline Mask read(const char* file)
{
  Mask mask;
  std::ifstream m(file);
  std::string line;
  while (std::getline(m, line)) {
    if (line.empty() || line[0] == '#') continue;
    std::istringstream ss(line);
    int ieta, iphi;
    if (ss >> ieta >> iphi) mask.insert({ieta, iphi});
  }
  return mask;
}
}  // namespace towermask

#endif
