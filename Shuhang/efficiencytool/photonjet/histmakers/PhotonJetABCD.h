// The prompt-photon yield S of the ABCD method with signal leakage, shared by PhotonXsec.C and PhotonClosure.C.
// A, B, C, D are the counts of the four regions, f_X = S_X / S_A the signal leakage from signal simulation, and R the
// correlation of the background, R = A D / (B C) of background clusters (1 when isolation and ID are independent):
// A - S = R (B - f_B S) (C - f_C S) / (D - f_D S).
#pragma once
#include <TH1.h>
#include <TRandom.h>
#include <cmath>
#include <limits>

namespace PJ {
// The root in [0, A] of (f_D - R f_B f_C) S^2 - (A f_D + D - R B f_C - R C f_B) S + (A D - R B C) = 0, the one that
// becomes A - R B C / D without leakage.
inline double PromptYield(double A, double B, double C, double D, double fB, double fC, double fD, double R = 1)
{
    const double a = fD - R * fB * fC, b = -(A * fD + D - R * B * fC - R * C * fB), c = A * D - R * B * C;
    const double linear = -c / b;
    if (std::fabs(a) < 1e-12 * std::fabs(b)) return linear;
    const double disc = b * b - 4 * a * c;
    if (disc < 0) return std::numeric_limits<double>::quiet_NaN();
    const double r1 = (-b - std::sqrt(disc)) / (2 * a), r2 = (-b + std::sqrt(disc)) / (2 * a);
    return std::fabs(r1 - linear) < std::fabs(r2 - linear) ? r1 : r2;
}
// S in one bin of the region histograms and its statistical error from Gaussian toys of the four counts, and the
// error of the purity S / A from the same toys, where A's own fluctuation cancels in part (S_err / A would not).
struct Yield { double value = 0, error = 0, purity_error = 0; };
inline Yield PromptYield(const TH1 *A, const TH1 *B, const TH1 *C, const TH1 *D, int bin, double fB, double fC, double fD, TRandom &rng, double R = 1)
{
    Yield y;
    y.value = PromptYield(A->GetBinContent(bin), B->GetBinContent(bin), C->GetBinContent(bin), D->GetBinContent(bin), fB, fC, fD, R);
    double sum = 0, sum2 = 0, psum = 0, psum2 = 0;
    int n = 0, np = 0;
    for (int t = 0; t < 2000; ++t) {
        auto draw = [&](const TH1 *h) { return std::max(0., rng.Gaus(h->GetBinContent(bin), h->GetBinError(bin))); };
        const double a = draw(A), b = draw(B), c = draw(C), d = draw(D);
        const double s = PromptYield(a, b, c, d, fB, fC, fD, R);
        if (std::isfinite(s)) { sum += s; sum2 += s * s; ++n; }
        if (std::isfinite(s) && a > 0) { psum += s / a; psum2 += s * s / (a * a); ++np; }
    }
    y.error = n > 1 ? std::sqrt(std::max(0., sum2 / n - (sum / n) * (sum / n))) : 0;
    y.purity_error = np > 1 ? std::sqrt(std::max(0., psum2 / np - (psum / np) * (psum / np))) : 0;
    return y;
}
} // namespace PJ
