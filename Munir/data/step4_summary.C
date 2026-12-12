// step4_summary.C — Step 4 summary: photon-trigger efficiency (scheme A) from the per-run step4_fill.C files,
//   efficiency = sum_runs w fired / sum_runs w all,   w = exposure / scaled count of the reference bit in the run,
// for tight isolated candidates at 16-32 GeV, per class, reference bit 12 (bit 14 as a check); also per 1 GeV E_T bin,
// per level, unweighted, and the runs with a low efficiency.
// An optional second file (another analysis' trigger file) is compared run by run.
//
// Usage: ls output/<tag>/step4/*.root > step4_files.txt
//        root -l -b -q 'data/step4_summary.C("step4_files.txt")'

#include <TFile.h>
#include <TH1.h>
#include <TH2.h>
#include <TH3.h>
#include <TKey.h>

#include <cmath>
#include <fstream>
#include <iostream>
#include <map>
#include <memory>
#include <string>
#include <vector>

namespace step4s {
const double cLo[3] = {0, 20, 50}, cHi[3] = {20, 50, 80};
const char* levName[3] = {"accepted", "tight", "tight_iso"};

double info(TH1* h, const char* label)
{
  const int b = h->GetXaxis()->FindFixBin(label);
  return b > 0 ? h->GetBinContent(b) : NAN;
}
// sum of a (E_T x centrality) histogram over etLo <= E_T < etHi and one class (bin centres)
double sum2(TH2* h, double etLo, double etHi, int k)
{
  double s = 0;
  for (int x = 1; x <= h->GetNbinsX(); ++x) {
    const double e = h->GetXaxis()->GetBinCenter(x);
    if (e < etLo || e >= etHi) continue;
    for (int y = 1; y <= h->GetNbinsY(); ++y) {
      const double c = h->GetYaxis()->GetBinCenter(y);
      if (c >= cLo[k] && c < cHi[k]) s += h->GetBinContent(x, y);
    }
  }
  return s;
}
struct RunData {
  int run = 0;
  double exposure = 0, scaled[2] = {0, 0};
  double all[2][3][3] = {}, fired[2][3][3] = {};   // [ref][level][class], 16-32 GeV
  std::vector<double> allEt[3], firedEt[3];          // ref 12, tight_iso, per 1 GeV bin 5-50
};
}  // namespace step4s

void step4_summary(const char* fileList, const char* refFile = "")
{
  using namespace step4s;
  const int refBit[2] = {12, 14};
  std::vector<RunData> runs;
  std::ifstream in(fileList);
  std::string path;
  int bad = 0;
  while (std::getline(in, path)) {
    if (path.empty() || path[0] == '#') continue;
    std::unique_ptr<TFile> f(TFile::Open(path.c_str()));
    if (!f || f->IsZombie()) { ++bad; continue; }
    TH1* hi = (TH1*)f->Get("h_run_info");
    if (!hi) { ++bad; continue; }
    RunData d;
    d.run = (int)info(hi, "run");
    d.exposure = info(hi, "exposure");
    d.scaled[0] = info(hi, "scaled12");
    d.scaled[1] = info(hi, "scaled14");
    bool ok = true;
    for (int r = 0; r < 2 && ok; ++r)
      for (int l = 0; l < 3 && ok; ++l) {
        TH2* a = (TH2*)f->Get(Form("h_trig_all_ref%d_%s", refBit[r], levName[l]));
        TH2* b = (TH2*)f->Get(Form("h_trig_fired_ref%d_%s", refBit[r], levName[l]));
        if (!a || !b) { ok = false; break; }
        for (int k = 0; k < 3; ++k) { d.all[r][l][k] = sum2(a, 16, 32, k); d.fired[r][l][k] = sum2(b, 16, 32, k); }
        if (r == 0 && l == 2)
          for (int k = 0; k < 3; ++k)
            for (int x = 1; x <= a->GetNbinsX(); ++x) {
              double sa = 0, sb = 0;
              for (int y = 1; y <= a->GetNbinsY(); ++y) {
                const double c = a->GetYaxis()->GetBinCenter(y);
                if (c >= cLo[k] && c < cHi[k]) { sa += a->GetBinContent(x, y); sb += b->GetBinContent(x, y); }
              }
              d.allEt[k].push_back(sa);
              d.firedEt[k].push_back(sb);
            }
      }
    if (!ok) { ++bad; continue; }
    runs.push_back(d);
  }
  std::cout << "run files read: " << runs.size() << (bad ? Form(" (%d unreadable or incomplete)", bad) : "") << "\n";
  int withExp = 0;
  double expTot = 0;
  for (auto& d : runs) if (d.exposure > 0) { ++withExp; expTot += d.exposure; }
  std::cout << Form("runs with exposure: %d, exposure %.6g\n", withExp, expTot);

  // ---- the efficiency per class, per reference bit and level, 16-32 GeV ----
  std::cout << "\nEfficiency, 16-32 GeV, weight = exposure / scaled count of the reference bit\n"
            << "  ref  level        class      weighted          unweighted     candidates  runs used\n";
  for (int r = 0; r < 2; ++r)
    for (int l = 0; l < 3; ++l)
      for (int k = 0; k < 3; ++k) {
        double num = 0, den = 0, var = 0, n = 0, nf = 0;
        int used = 0;
        for (auto& d : runs) {
          n += d.all[r][l][k];
          nf += d.fired[r][l][k];
          if (!(d.exposure > 0) || !(d.scaled[r] > 0) || d.all[r][l][k] <= 0) continue;
          const double w = d.exposure / d.scaled[r];
          num += w * d.fired[r][l][k];
          den += w * d.all[r][l][k];
          ++used;
        }
        const double eff = den > 0 ? num / den : NAN;
        for (auto& d : runs)
          if (d.exposure > 0 && d.scaled[r] > 0) { const double w = d.exposure / d.scaled[r]; var += w * w * d.all[r][l][k]; }
        const double err = den > 0 ? std::sqrt(var * eff * (1 - eff)) / den : NAN;
        std::cout << Form("  %3d  %-10s  %2.0f-%2.0f %%   %.4f +- %.4f   %.4f        %9.0f   %d\n", refBit[r], levName[l], cLo[k],
                          cHi[k], eff, err, n > 0 ? nf / n : NAN, n, used);
      }
  std::cout << "PPG12 working point, ref 12, tight_iso, all runs: 0.9730 / 0.9695 / 0.9514\n";

  // ---- flatness in E_T, ref 12, tight_iso ----
  std::cout << "\nEfficiency per E_T bin (ref 12, tight_iso, weighted)\n  E_T [GeV]   ";
  for (int k = 0; k < 3; ++k) std::cout << Form("     %2.0f-%2.0f %%       ", cLo[k], cHi[k]);
  std::cout << "\n";
  const int nEt = runs.empty() ? 0 : runs[0].allEt[0].size();
  for (int x = 0; x < nEt; ++x) {
    const double lo = 5 + x;   // axis 5-50 GeV, 1 GeV bins (step4_fill.C)
    if (lo < 10 || lo >= 40) continue;
    std::cout << Form("  %2.0f-%2.0f      ", lo, lo + 1);
    for (int k = 0; k < 3; ++k) {
      double num = 0, den = 0, n = 0;
      for (auto& d : runs) {
        n += d.allEt[k][x];
        if (!(d.exposure > 0) || !(d.scaled[0] > 0)) continue;
        const double w = d.exposure / d.scaled[0];
        num += w * d.firedEt[k][x];
        den += w * d.allEt[k][x];
      }
      if (den > 0) std::cout << Form("  %.4f (%7.0f)  ", num / den, n);
      else std::cout << "      -             ";
    }
    std::cout << "\n";
  }

  // ---- runs with a low efficiency (ref 12, tight_iso, all classes, 16-32 GeV) ----
  int low = 0, shown = 0;
  std::cout << "\nRuns with at least 20 candidates and an efficiency below 0.5 (ref 12, tight_iso, 16-32 GeV), first 20:\n";
  for (auto& d : runs) {
    double a = 0, f = 0;
    for (int k = 0; k < 3; ++k) { a += d.all[0][2][k]; f += d.fired[0][2][k]; }
    if (a < 20 || f / a >= 0.5) continue;
    ++low;
    if (shown++ < 20) std::cout << Form("  run %d: %.0f / %.0f = %.3f, exposure %.4g\n", d.run, f, a, f / a, d.exposure);
  }
  std::cout << "  " << low << " runs\n";

  if (!refFile || !refFile[0]) return;

  // ---- the reference file ----
  std::unique_ptr<TFile> hf(TFile::Open(refFile));
  if (!hf || hf->IsZombie()) { std::cout << "ERROR: cannot open " << refFile << "\n"; return; }
  std::cout << "\nObjects in the reference file (first 60):\n";
  int nk = 0;
  for (TObject* o : *hf->GetListOfKeys()) {
    TKey* key = (TKey*)o;
    if (nk++ >= 60) break;
    TObject* obj = key->ReadObj();
    std::cout << Form("  %-40s %s", key->GetName(), key->GetClassName());
    if (auto* h = dynamic_cast<TH1*>(obj)) {
      std::cout << Form("  x %d [%g,%g]", h->GetNbinsX(), h->GetXaxis()->GetXmin(), h->GetXaxis()->GetXmax());
      if (h->GetDimension() > 1) std::cout << Form("  y %d [%g,%g]", h->GetNbinsY(), h->GetYaxis()->GetXmin(), h->GetYaxis()->GetXmax());
      if (h->GetDimension() > 2) std::cout << Form("  z %d [%g,%g]", h->GetNbinsZ(), h->GetZaxis()->GetXmin(), h->GetZaxis()->GetXmax());
      std::cout << Form("  entries %.0f", h->GetEntries());
    }
    std::cout << "\n";
  }
  std::map<int, const RunData*> ours;
  for (auto& d : runs) ours[d.run] = &d;

  // exposure run by run
  if (TH1* he = (TH1*)hf->Get("h_exposure_run")) {
    int same = 0, diff = 0, onlyRef = 0;
    for (int b = 1; b <= he->GetNbinsX(); ++b) {
      if (he->GetBinContent(b) <= 0) continue;
      const int run = (int)std::lround(he->GetXaxis()->GetBinCenter(b));
      auto it = ours.find(run);
      if (it == ours.end()) { ++onlyRef; continue; }
      if (std::fabs(it->second->exposure - he->GetBinContent(b)) <= 1e-6 * he->GetBinContent(b)) ++same; else ++diff;
    }
    std::cout << Form("\nh_exposure_run: runs equal %d, different %d, only in the reference file %d\n", same, diff, onlyRef);
  }

  // candidate counts run by run (the reference run x E_T x centrality histograms)
  for (int r = 0; r < 2; ++r)
    for (int l = 0; l < 3; ++l) {
      TH3* ha = dynamic_cast<TH3*>(hf->Get(Form("h_trig_all_ref%d_%s", refBit[r], levName[l])));
      TH3* hb = dynamic_cast<TH3*>(hf->Get(Form("h_trig_fired_ref%d_%s", refBit[r], levName[l])));
      if (!ha || !hb) { std::cout << "\nh_trig_all/fired_ref" << refBit[r] << "_" << levName[l] << ": not found as TH3 in the reference file\n"; continue; }
      const bool classAxis = ha->GetZaxis()->GetXmax() <= 3.5;   // centrality axis as class index?
      double refTot[2][3] = {}, ourTot[2][3] = {};
      int same = 0, diff = 0, onlyRef = 0, shownD = 0;
      for (int x = 1; x <= ha->GetNbinsX(); ++x) {
        const int run = (int)std::lround(ha->GetXaxis()->GetBinCenter(x));
        double v[2][3] = {};
        for (int y = 1; y <= ha->GetNbinsY(); ++y) {
          const double e = ha->GetYaxis()->GetBinCenter(y);
          if (e < 16 || e >= 32) continue;
          for (int z = 1; z <= ha->GetNbinsZ(); ++z) {
            const double c = ha->GetZaxis()->GetBinCenter(z);
            int k = -1;
            if (classAxis) k = (int)std::floor(c);
            else for (int kk = 0; kk < 3; ++kk) if (c >= cLo[kk] && c < cHi[kk]) k = kk;
            if (k < 0 || k > 2) continue;
            v[0][k] += ha->GetBinContent(x, y, z);
            v[1][k] += hb->GetBinContent(x, y, z);
          }
        }
        if (v[0][0] + v[0][1] + v[0][2] <= 0) continue;
        for (int k = 0; k < 3; ++k) { refTot[0][k] += v[0][k]; refTot[1][k] += v[1][k]; }
        auto it = ours.find(run);
        if (it == ours.end()) { ++onlyRef; continue; }
        bool eq = true;
        for (int k = 0; k < 3; ++k)
          if (it->second->all[r][l][k] != v[0][k] || it->second->fired[r][l][k] != v[1][k]) eq = false;
        if (eq) ++same;
        else {
          ++diff;
          if (shownD++ < 5)
            std::cout << Form("    run %d all reference/ours %.0f/%.0f %.0f/%.0f %.0f/%.0f\n", run, v[0][0], it->second->all[r][l][0], v[0][1],
                              it->second->all[r][l][1], v[0][2], it->second->all[r][l][2]);
        }
      }
      for (auto& d : runs)
        for (int k = 0; k < 3; ++k) { ourTot[0][k] += d.all[r][l][k]; ourTot[1][k] += d.fired[r][l][k]; }
      std::cout << Form("\nref %d %s (reference E_T axis %s, centrality axis %s), 16-32 GeV: runs equal %d, different %d, only in the reference file %d\n",
                        refBit[r], levName[l], ha->GetYaxis()->GetXbins()->GetSize() ? "variable" : "fixed",
                        classAxis ? "class index" : "percent", same, diff, onlyRef);
      for (int k = 0; k < 3; ++k)
        std::cout << Form("    %2.0f-%2.0f %%: all reference %.0f ours %.0f, fired reference %.0f ours %.0f\n", cLo[k], cHi[k], refTot[0][k], ourTot[0][k],
                          refTot[1][k], ourTot[1][k]);
    }
}
