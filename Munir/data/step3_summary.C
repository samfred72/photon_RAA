// step3_summary.C — Step 3 summary: exposure, luminosity, vertex fractions and events per class (scheme A) from the
// merged step3_fill.C output.
//   luminosity      = exposure / sigma_MB                    (sigma_MB = 6.324 b, MBD N&S >= 2)
//   vertex fraction = events with |z| <= 10 cm / events with |z| < 60 cm, per class
//   events / class  = exposure x sigma_inel / sigma_MB x class width x vertex fraction   (sigma_inel = 6.825 b)
// An optional second file (another analysis' spectrum_data file) is compared number by number.
//
// Usage: root -l -b -q 'data/step3_summary.C("<step 3 merged>")'

#include <TFile.h>
#include <TH1.h>
#include <TH2.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <memory>
#include <utility>
#include <vector>

namespace step3s {
struct Numbers { double exposure = 0; int runs = 0; double vf[3] = {0, 0, 0}, evt[3] = {0, 0, 0}; };

Numbers compute(TFile& f, const char* label)
{
  const double sigmaMB = 6.324, sigmaInel = 6.825;   // barn
  const double cLo[3] = {0, 20, 50}, cHi[3] = {20, 50, 80};
  Numbers n;
  TH1* e = (TH1*)f.Get("h_exposure_run");
  TH2* v = (TH2*)f.Get("h_vertexz_centrality");
  if (!e || !v) { std::cout << "ERROR: " << label << ": missing h_exposure_run or h_vertexz_centrality\n"; return n; }
  n.exposure = e->Integral();
  for (int b = 1; b <= e->GetNbinsX(); ++b) if (e->GetBinContent(b) > 0) ++n.runs;
  const int z10a = v->GetXaxis()->FindBin(-9.999), z10b = v->GetXaxis()->FindBin(9.999);
  const int z60a = v->GetXaxis()->FindBin(-59.999), z60b = v->GetXaxis()->FindBin(59.999);
  std::cout << "\n" << label << "\n"
            << Form("  exposure %.5g minimum-bias events in %d runs, luminosity %.4f nb^-1\n", n.exposure, n.runs,
                    n.exposure / (sigmaMB * 1e9));
  for (int c = 0; c < 3; ++c) {
    const int ya = v->GetYaxis()->FindBin(cLo[c] + 1e-3), yb = v->GetYaxis()->FindBin(cHi[c] - 1e-3);
    const double in10 = v->Integral(z10a, z10b, ya, yb), in60 = v->Integral(z60a, z60b, ya, yb);
    n.vf[c] = in60 > 0 ? in10 / in60 : 0;
    n.evt[c] = n.exposure * sigmaInel / sigmaMB * (cHi[c] - cLo[c]) / 100. * n.vf[c];
    std::cout << Form("  %2.0f-%2.0f %%: vertex fraction %.4f (%.0f / %.0f events), equivalent events %.5g\n", cLo[c], cHi[c],
                      n.vf[c], in10, in60, n.evt[c]);
  }
  return n;
}
}  // namespace step3s

void step3_summary(const char* ourFile, const char* refFile = "")
{
  TFile fo(ourFile);
  if (fo.IsZombie()) { std::cout << "ERROR: cannot open " << ourFile << "\n"; return; }
  const auto o = step3s::compute(fo, Form("FIRST: %s", ourFile));
  if (!refFile || !refFile[0]) return;
  std::unique_ptr<TFile> fh(TFile::Open(refFile));
  if (!fh || fh->IsZombie()) { std::cout << "ERROR: cannot open " << refFile << "\n"; return; }
  const auto h = step3s::compute(*fh, Form("SECOND: %s", refFile));

  std::cout << "\nfirst / second: exposure " << Form("%.6f", h.exposure > 0 ? o.exposure / h.exposure : 0.) << ", runs " << o.runs
            << " / " << h.runs << ", vertex fraction";
  for (int c = 0; c < 3; ++c) std::cout << Form(" %.6f", h.vf[c] > 0 ? o.vf[c] / h.vf[c] : 0.);
  std::cout << "\n";

  // exposure run by run: runs in only one file, and the runs with the largest differences
  TH1* eo = (TH1*)fo.Get("h_exposure_run");
  TH1* eh = (TH1*)fh->Get("h_exposure_run");
  int onlyOurs = 0, onlyRef = 0, differ = 0, differ1 = 0;
  double maxd = 0;
  std::vector<std::pair<double, double>> diffs;   // (|ratio - 1|, run)
  std::vector<double> onlyRefRuns, onlyOursRuns;
  for (int b = 1; b <= eo->GetNbinsX(); ++b) {
    const double run = eo->GetBinCenter(b), a = eo->GetBinContent(b), z = eh->GetBinContent(eh->FindBin(run));
    if (a > 0 && z <= 0) { ++onlyOurs; onlyOursRuns.push_back(run); }
    else if (z > 0 && a <= 0) { ++onlyRef; onlyRefRuns.push_back(run); }
    else if (a > 0 && z > 0) {
      const double d = std::fabs(a / z - 1);
      maxd = std::max(maxd, d);
      if (d > 1e-6) ++differ;
      if (d > 1e-2) ++differ1;
      diffs.push_back({d, run});
    }
  }
  std::sort(diffs.rbegin(), diffs.rend());
  std::cout << "runs with the largest exposure difference:\n";
  for (size_t i = 0; i < diffs.size() && i < 10; ++i) {
    const double run = diffs[i].second, a = eo->GetBinContent(eo->FindBin(run)), z = eh->GetBinContent(eh->FindBin(run));
    std::cout << Form("  run %.0f: first %.6g, second %.6g, ratio %.6f\n", run, a, z, a / z);
  }
  auto list = [](const char* what, const std::vector<double>& runs) {
    if (runs.empty()) return;
    std::cout << what;
    for (double r : runs) std::cout << Form(" %.0f", r);
    std::cout << "\n";
  };
  list("runs only in the first file:", onlyOursRuns);
  list("runs only in the second file:", onlyRefRuns);
  std::cout << Form("runs only in the first %d, only in the second %d, with a different exposure %d (more than 1 %%: %d), "
                    "largest difference %.2e\n", onlyOurs, onlyRef, differ, differ1, maxd);
}
