// scheme_inputs.C — the per-class inputs of step 8 for one centrality scheme, ready to pass on:
//   vertex fraction = events with |z| <= 10 cm / events with |z| < 60 cm (merged step 3 file)
//   trigger eff.    = sum_runs w fired / sum_runs w all, w = exposure / scaled count of the reference bit, candidates of
//                     the given level at 16-32 GeV (per-run step 4 files), binomial error on the weights
// The last line printed, "for step8_raa.C: "vf0,vf1,..","eps0,eps1,..."", is read by run/stage3_chain.csh.
// For scheme A the numbers equal those of step3_summary.C and step4_summary.C.
//
// Usage: root -l -b -q 'data/scheme_inputs.C("<step 3 merged>","<step 4 folder>","B")'

#include <TFile.h>
#include <TH1.h>
#include <TH2.h>
#include <TSystem.h>

#include <cmath>
#include <iostream>
#include <memory>
#include <string>
#include <vector>

#include "../common/CentClasses.h"

void scheme_inputs(const char* step3Merged, const char* step4Dir, const char* scheme = "A", const char* level = "tight_iso", int refBit = 12)
{
  TH1::AddDirectory(false);
  const std::vector<int> cls = centcls::scheme(scheme ? scheme : "A");
  const int nC = (int)cls.size();
  const double* cLo = centcls::kLo;
  const double* cHi = centcls::kHi;

  // vertex fractions
  std::vector<double> vf(nC, 0);
  {
    std::unique_ptr<TFile> f(TFile::Open(step3Merged));
    TH2* v = f ? (TH2*)f->Get("h_vertexz_centrality") : nullptr;
    if (!v) { std::cout << "ERROR: no h_vertexz_centrality in " << step3Merged << "\n"; return; }
    const int z10a = v->GetXaxis()->FindBin(-9.999), z10b = v->GetXaxis()->FindBin(9.999);
    const int z60a = v->GetXaxis()->FindBin(-59.999), z60b = v->GetXaxis()->FindBin(59.999);
    for (int k = 0; k < nC; ++k) {
      const int c = cls[k];
      const int ya = v->GetYaxis()->FindBin(cLo[c] + 1e-3), yb = v->GetYaxis()->FindBin(cHi[c] - 1e-3);
      const double in10 = v->Integral(z10a, z10b, ya, yb), in60 = v->Integral(z60a, z60b, ya, yb);
      vf[k] = in60 > 0 ? in10 / in60 : 0;
    }
  }

  // trigger efficiencies
  std::vector<double> num(nC, 0), den(nC, 0), var(nC, 0);
  int nFiles = 0, nUsed = 0;
  void* d = gSystem->OpenDirectory(step4Dir);
  if (!d) { std::cout << "ERROR: cannot open " << step4Dir << "\n"; return; }
  while (const char* e = gSystem->GetDirEntry(d)) {
    const std::string name(e);
    if (name.size() < 6 || name.substr(name.size() - 5) != ".root") continue;
    std::unique_ptr<TFile> f(TFile::Open((std::string(step4Dir) + "/" + name).c_str()));
    if (!f || f->IsZombie()) continue;
    ++nFiles;
    TH1* info = (TH1*)f->Get("h_run_info");
    TH2* hA = (TH2*)f->Get(Form("h_trig_all_ref%d_%s", refBit, level));
    TH2* hF = (TH2*)f->Get(Form("h_trig_fired_ref%d_%s", refBit, level));
    if (!info || !hA || !hF) continue;
    auto lab = [&](const char* l) { return info->GetBinContent(info->GetXaxis()->FindBin(l)); };
    const double ex = lab("exposure"), sc = lab(Form("scaled%d", refBit));
    if (!(ex > 0) || !(sc > 0)) continue;
    ++nUsed;
    const double w = ex / sc;
    const int x1 = hA->GetXaxis()->FindBin(16 + 1e-6), x2 = hA->GetXaxis()->FindBin(32 - 1e-6);
    for (int k = 0; k < nC; ++k) {
      const int c = cls[k];
      const int y1 = hA->GetYaxis()->FindBin(cLo[c] + 1e-6), y2 = hA->GetYaxis()->FindBin(cHi[c] - 1e-6);
      const double a = hA->Integral(x1, x2, y1, y2), fr = hF->Integral(x1, x2, y1, y2);
      if (a <= 0) continue;
      num[k] += w * fr;
      den[k] += w * a;
      var[k] += w * w * a;
    }
  }
  gSystem->FreeDirectory(d);

  std::cout << "Scheme " << scheme << ", step 3: " << step3Merged << ", step 4: " << step4Dir << " (" << nUsed << " of " << nFiles
            << " runs with exposure), level " << level << ", reference bit " << refBit << "\n";
  std::string vfs, effs;
  for (int k = 0; k < nC; ++k) {
    const int c = cls[k];
    const double eff = den[k] > 0 ? num[k] / den[k] : NAN;
    const double err = den[k] > 0 ? std::sqrt(var[k] * eff * (1 - eff)) / den[k] : NAN;
    std::cout << Form("  %2.0f-%2.0f %% (class %d): vertex fraction %.4f, trigger efficiency %.4f +- %.4f\n", cLo[c], cHi[c], c, vf[k], eff, err);
    vfs += Form("%s%.4f", k ? "," : "", vf[k]);
    effs += Form("%s%.4f", k ? "," : "", eff);
  }
  std::cout << "for step8_raa.C:  \"" << vfs << "\",\"" << effs << "\"\n";
}
