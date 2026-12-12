// AbcdFit.h — prompt-photon yield of one E_T bin from the four ABCD regions, by a Poisson likelihood fit.
//
// Model of the expected counts (signal S in region A, background b in A, background ratios x and y):
//   A = S     + b
//   B = f_B S + b x            (tight, non-isolated)
//   C = f_C S + b y            (non-tight, isolated)
//   D = f_D S + b x y R        (non-tight, non-isolated; R = R_bkg, 1 when the background's isolation does not depend
//                               on its ID)
// with S, b, x, y >= 0. The signal leakages f_B, f_C, f_D come from the simulation and enter as Gaussian-constrained
// parameters (their simulation errors), so their uncertainty is part of the error of S.
// Each region is a Poisson term. Weighted counts (n, error e) enter as effective counts n_eff = (n/e)^2 with the expected
// value scaled by the same factor, so unweighted counts are plain Poisson.
// Four counts and four free parameters: when the solution is physical, the best fit reproduces the counts exactly and S
// equals the algebraic ABCD solution. When it is not (e.g. purity above 1), the fit stops at the boundary (b = 0).
// The error of S is the MINOS interval (asymmetric), at Delta(-ln L) = 0.5.
//
// Also: smoothPurity(), a cross-check that fits P(E_T) = 1 - c exp(-d E_T) to the per-bin purities.
#ifndef ISOPHOTON_ABCDFIT_H
#define ISOPHOTON_ABCDFIT_H

#include <Math/Factory.h>
#include <Math/Functor.h>
#include <Math/Minimizer.h>
#include <TF1.h>
#include <TH1.h>

#include <algorithm>
#include <cmath>
#include <memory>
#include <string>
#include <vector>

namespace abcd {

struct Region { double n = 0, err = 0; };          // content and error of one region in one bin
struct Leak { double f = 0, err = 0; };            // f_X and its error

struct Result {
  bool ok = false;
  double S = 0, errLo = 0, errHi = 0;              // prompt yield, MINOS errors (positive numbers)
  double b = 0, x = 0, y = 0;
  double purity = 0, purityLo = 0, purityHi = 0;   // S / A_observed
  int status = -1;
  double err() const { return 0.5 * (errLo + errHi); }
};

namespace detail {
// effective count and scale of a possibly weighted count: n = scale * nEff
inline void effective(const Region& r, double& nEff, double& scale)
{
  if (r.n > 0 && r.err > 0) {
    nEff = (r.n / r.err) * (r.n / r.err);
    scale = r.n / nEff;
  } else {
    nEff = std::max(r.n, 0.);
    scale = 1;
  }
}
// -ln of a Poisson term without the constant: mu - n ln mu
inline double poissonTerm(double mu, double n)
{
  if (mu <= 0) return n > 0 ? 1e30 : 0;
  return mu - (n > 0 ? n * std::log(mu) : 0);
}
// physical root of the ABCD condition (A - S)(D - f_D S) = R (B - f_B S)(C - f_C S), for a start value only
inline double startS(const Region* N, const Leak* L, double R)
{
  const double A = N[0].n, B = N[1].n, C = N[2].n, D = N[3].n;
  const double fB = L[0].f, fC = L[1].f, fD = L[2].f;
  double hi = A;
  if (fB > 0) hi = std::min(hi, B / fB);
  if (fC > 0) hi = std::min(hi, C / fC);
  if (fD > 0) hi = std::min(hi, D / fD);
  auto g = [&](double S) { return (A - S) * (D - fD * S) - R * (B - fB * S) * (C - fC * S); };
  // bisection on [0, hi] when g changes sign, else the end closer to zero
  double lo = 0, up = std::max(hi, 0.);
  if (g(lo) * g(up) > 0) return std::fabs(g(lo)) < std::fabs(g(up)) ? lo : up;
  for (int it = 0; it < 200; ++it) {
    const double mid = 0.5 * (lo + up);
    (g(lo) * g(mid) <= 0 ? up : lo) = mid;
  }
  return 0.5 * (lo + up);
}
}  // namespace detail

// counts of regions A, B, C, D (in that order) and leakages f_B, f_C, f_D (in that order)
inline Result fit(const Region N[4], const Leak L[3], double R = 1)
{
  Result res;
  if (!(N[0].n > 0)) return res;
  double nEff[4], scale[4];
  for (int k = 0; k < 4; ++k) detail::effective(N[k], nEff[k], scale[k]);

  // parameters: 0 S, 1 b, 2 x, 3 y, 4 f_B, 5 f_C, 6 f_D
  auto nll = [&](const double* p) {
    const double S = p[0], b = p[1], x = p[2], y = p[3];
    const double mu[4] = {S + b, p[4] * S + b * x, p[5] * S + b * y, p[6] * S + b * x * y * R};
    double v = 0;
    for (int k = 0; k < 4; ++k) v += detail::poissonTerm(mu[k] / scale[k], nEff[k]);
    for (int k = 0; k < 3; ++k)
      if (L[k].err > 0) v += 0.5 * std::pow((p[4 + k] - L[k].f) / L[k].err, 2);
    return v;
  };

  std::unique_ptr<ROOT::Math::Minimizer> m(ROOT::Math::Factory::CreateMinimizer("Minuit2", "Migrad"));
  if (!m) m.reset(ROOT::Math::Factory::CreateMinimizer("Minuit", "Migrad"));
  if (!m) return res;
  ROOT::Math::Functor fcn(nll, 7);
  m->SetFunction(fcn);
  m->SetErrorDef(0.5);   // -ln L
  m->SetMaxFunctionCalls(100000);
  m->SetTolerance(1e-4);
  m->SetPrintLevel(-1);

  const double A = N[0].n;
  const double S0 = std::clamp(detail::startS(N, L, R), 0., A);
  const double b0 = std::max(A - S0, 1e-3 * A);
  const double x0 = std::max((N[1].n - L[0].f * S0) / b0, 1e-6);
  const double y0 = std::max((N[2].n - L[1].f * S0) / b0, 1e-6);
  m->SetLowerLimitedVariable(0, "S", S0, 0.05 * A + 1e-3, 0.);
  m->SetLowerLimitedVariable(1, "b", b0, 0.05 * A + 1e-3, 0.);
  m->SetLowerLimitedVariable(2, "x", x0, 0.1 * x0 + 1e-6, 0.);
  m->SetLowerLimitedVariable(3, "y", y0, 0.1 * y0 + 1e-6, 0.);
  const char* fn[3] = {"fB", "fC", "fD"};
  for (int k = 0; k < 3; ++k) {
    if (L[k].err > 0) m->SetLowerLimitedVariable(4 + k, fn[k], L[k].f, L[k].err, 0.);
    else m->SetFixedVariable(4 + k, fn[k], L[k].f);
  }
  if (!m->Minimize()) { m->Minimize(); }
  res.status = m->Status();
  const double* p = m->X();
  res.S = p[0];
  res.b = p[1];
  res.x = p[2];
  res.y = p[3];
  double lo = 0, up = 0;
  if (m->GetMinosError(0, lo, up)) {
    res.errLo = std::fabs(lo);
    res.errHi = std::fabs(up);
  } else {
    m->Hesse();
    res.errLo = res.errHi = m->Errors()[0];
  }
  res.purity = res.S / A;
  res.purityLo = res.errLo / A;
  res.purityHi = res.errHi / A;
  res.ok = std::isfinite(res.S);
  return res;
}

// purity without leakage, 1 - B C / (A D), and its error from the four region errors; false if A or D is empty
inline bool rawPurity(const Region N[4], double& value, double& error)
{
  value = error = 0;
  if (!(N[0].n > 0) || !(N[3].n > 0)) return false;
  const double bkgShare = N[1].n * N[2].n / (N[0].n * N[3].n);
  value = 1 - bkgShare;
  double rel2 = 0;
  for (int k = 0; k < 4; ++k) {
    if (!(N[k].n > 0)) return true;   // no error when B or C is empty
    rel2 += (N[k].err / N[k].n) * (N[k].err / N[k].n);
  }
  error = bkgShare * std::sqrt(rel2);
  return true;
}

// R_bkg of every bin of `edges` from a histogram whose bins have exactly those edges; empty vector if one is missing
inline std::vector<double> rbkgPerBin(const TH1* h, const std::vector<double>& edges)
{
  std::vector<double> r;
  if (!h) return r;
  for (size_t i = 0; i + 1 < edges.size(); ++i) {
    const int j = h->GetXaxis()->FindFixBin(0.5 * (edges[i] + edges[i + 1]));
    const bool sameEdges = std::fabs(h->GetXaxis()->GetBinLowEdge(j) - edges[i]) < 1e-6 && std::fabs(h->GetXaxis()->GetBinUpEdge(j) - edges[i + 1]) < 1e-6;
    if (!sameEdges || !(h->GetBinContent(j) > 0)) return {};
    r.push_back(h->GetBinContent(j));
  }
  return r;
}

// cross-check of the per-bin purities: P(E_T) = 1 - c exp(-d E_T), fitted to the bins of h with content > 0
inline TF1* smoothPurity(TH1* h, const std::string& name, double lo, double hi)
{
  TF1* f = new TF1(name.c_str(), "1 - [0]*exp(-[1]*x)", lo, hi);
  f->SetParameters(0.5, 0.05);
  f->SetParLimits(0, 0., 10.);
  f->SetParLimits(1, 0., 1.);
  h->Fit(f, "QNR0");
  return f;
}

}  // namespace abcd

#endif
