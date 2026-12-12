// MetaJson.h
// Reading numbers from the JSON text that the trees store in TObjString metadata (meta/trigger_run_info,
// meta/constants). A double is stored either as a plain number or as {"f64": <64-bit pattern>}.
#ifndef ISOPHOTON_METAJSON_H
#define ISOPHOTON_METAJSON_H

#include <cmath>
#include <cstring>
#include <string>
#include <vector>

namespace metajson {
// one element: a plain number, or {"f64": <bit pattern>}
inline double value(const std::string& e)
{
  const size_t f = e.find("\"f64\"");
  if (f != std::string::npos) {
    const unsigned long long bits = std::stoull(e.substr(e.find(':', f) + 1));
    double v;
    std::memcpy(&v, &bits, sizeof v);
    return v;
  }
  try { return std::stod(e); } catch (...) { return NAN; }
}

// element `index` of the top-level array under "key"; NaN if not found
inline double arrayElement(const std::string& js, const std::string& key, int index)
{
  const size_t k = js.find("\"" + key + "\"");
  if (k == std::string::npos) return NAN;
  const size_t open = js.find('[', k);
  if (open == std::string::npos) return NAN;
  int depth = 0, elem = 0;
  size_t start = open + 1;
  for (size_t i = open + 1; i < js.size(); ++i) {
    const char ch = js[i];
    if (ch == '{' || ch == '[') ++depth;
    else if (ch == '}') --depth;
    else if (ch == ']') {
      if (depth == 0) return elem == index ? value(js.substr(start, i - start)) : NAN;   // end of the array
      --depth;
    } else if (ch == ',' && depth == 0) {
      if (elem == index) return value(js.substr(start, i - start));
      ++elem;
      start = i + 1;
    }
  }
  return NAN;
}

// every element of the top-level array under "key"; empty if not found
inline std::vector<double> array(const std::string& js, const std::string& key)
{
  std::vector<double> out;
  const size_t k = js.find("\"" + key + "\"");
  if (k == std::string::npos) return out;
  const size_t open = js.find('[', k);
  if (open == std::string::npos) return out;
  int depth = 0;
  size_t start = open + 1;
  for (size_t i = open + 1; i < js.size(); ++i) {
    const char ch = js[i];
    if (ch == '{' || ch == '[') ++depth;
    else if (ch == '}') --depth;
    else if (ch == ']') {
      if (depth == 0) { if (i > start) out.push_back(value(js.substr(start, i - start))); break; }
      --depth;
    } else if (ch == ',' && depth == 0) {
      out.push_back(value(js.substr(start, i - start)));
      start = i + 1;
    }
  }
  return out;
}
}  // namespace metajson

#endif
