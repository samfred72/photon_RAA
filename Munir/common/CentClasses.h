// CentClasses.h — the centrality classes. Every fill macro books all classes in one pass; an event in 0-80 % belongs to
// one class of each scheme and is filled in both.
//   index 0, 1, 2    : 0-20, 20-50, 50-80 %          scheme A = {0, 1, 2}
//   index 3, 4, 5, 6 : 0-10, 10-20, 20-40, 40-80 %   scheme B = {3, 4, 5, 6}
// The class of an event is taken on cent_value - 0.5 (cent_value k is the (k-1)-k % slice).
#ifndef CENT_CLASSES_H
#define CENT_CLASSES_H

#include <cmath>
#include <string>
#include <vector>

namespace centcls {
constexpr int kN = 7;
constexpr double kLo[kN] = {0, 20, 50, 0, 10, 20, 40};
constexpr double kHi[kN] = {20, 50, 80, 10, 20, 40, 80};

// the class indices of centrality c (scheme A first), empty outside 0-80 %
inline std::vector<int> classesOf(double c)
{
  std::vector<int> v;
  if (!std::isfinite(c)) return v;
  for (int k = 0; k < kN; ++k)
    if (c >= kLo[k] && c < kHi[k]) v.push_back(k);
  return v;
}

// the class indices of a scheme, in increasing centrality: "A" (default) or "B"
inline std::vector<int> scheme(const std::string& s)
{
  if (s == "B") return {3, 4, 5, 6};
  return {0, 1, 2};
}

// "0-10 %" style label of class k
inline std::string label(int k) { return std::to_string((int)kLo[k]) + "-" + std::to_string((int)kHi[k]) + " %"; }
}  // namespace centcls

#endif
