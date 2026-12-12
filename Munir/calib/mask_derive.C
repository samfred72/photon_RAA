// mask_derive.C — the hot and cold tower mask from a tower map of mask_fill.C
//
// In each band of two eta rows, the 256 per-phi counts give a mean and spread with an iterative 3-sigma clip; a phi bin
// more than z_max spreads above (hot) or below (cold) the mean is masked in both rows of the band; bands with fewer
// than 10 photons are skipped.
// Output: <stem>.txt (one "ieta iphi # hot|cold, z = ..." per tower, the format of common/TowerMask.h), <stem>.root,
// <stem>_map.png and, with an old mask, <stem>_compare.png.
//
// Usage: root -l -b -q 'calib/mask_derive.C("<merged maps>","h_tower_z60","<out stem>","<old mask or empty>")'

#include <TCanvas.h>
#include <TFile.h>
#include <TH2D.h>
#include <TH2I.h>
#include <TStyle.h>

#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <set>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

// PPG12's fit_gauss_3sigma, as in MakeTowerMask.C: mean and spread, refined three times on the values within 3 spreads.
std::pair<double, double> ClippedMeanSpread(const std::vector<double>& x)
{
  double mean = 0, sigma = 0;
  for (double v : x) mean += v;
  mean /= x.size();
  for (double v : x) sigma += (v - mean) * (v - mean);
  sigma = std::sqrt(sigma / x.size());
  for (int it = 0; it < 3; ++it) {
    double sum = 0, sum2 = 0;
    int n = 0;
    for (double v : x)
      if (std::fabs(v - mean) < 3.0 * sigma) { sum += v; ++n; }
    if (n == 0) break;
    mean = sum / n;
    for (double v : x)
      if (std::fabs(v - mean) < 3.0 * sigma) sum2 += (v - mean) * (v - mean);
    sigma = std::sqrt(sum2 / n);
  }
  return {mean, sigma};
}

void mask_derive(const char* mapFile, const char* mapName, const char* outStem, const char* oldMaskFile = "",
                 double z_max = 2.0)
{
  gStyle->SetOptStat(0);
  const int n_eta = 96, n_phi = 256, eta_group = 2;
  TFile in(mapFile);
  TH2D* counts = (TH2D*)in.Get(mapName);
  if (!counts) { std::cout << "missing " << mapName << " in " << mapFile << "\n"; return; }
  counts->SetDirectory(nullptr);

  TH2D zvalues("h_tower_z", "z of the band count;band of two i#eta rows;i#phi", n_eta / eta_group, -0.5, n_eta / eta_group - 0.5,
               n_phi, -0.5, n_phi - 0.5);
  TH2I mask("h_tower_mask", Form("tower mask, |z| > %g (+1 hot, -1 cold);i#eta;i#phi", z_max), n_eta, -0.5, n_eta - 0.5, n_phi, -0.5,
            n_phi - 0.5);
  for (int b = 0; b < n_eta / eta_group; ++b) {
    std::vector<double> band(n_phi, 0.0);
    for (int de = 0; de < eta_group; ++de)
      for (int iy = 0; iy < n_phi; ++iy) band[iy] += counts->GetBinContent(b * eta_group + de + 1, iy + 1);
    double sum = 0;
    for (double v : band) sum += v;
    if (sum < 10) continue;
    const auto ms = ClippedMeanSpread(band);
    const double mean = ms.first, sigma = ms.second;
    if (sigma <= 0) continue;
    for (int iy = 0; iy < n_phi; ++iy) {
      const double z = (band[iy] - mean) / sigma;
      zvalues.SetBinContent(b + 1, iy + 1, z);
      if (std::fabs(z) <= z_max) continue;
      for (int de = 0; de < eta_group; ++de) mask.SetBinContent(b * eta_group + de + 1, iy + 1, z > 0 ? 1 : -1);
    }
  }

  // ---------------- the list ----------------
  int nHot = 0, nCold = 0;
  double inHot = 0, inCold = 0;
  const double total = counts->Integral();
  std::set<std::pair<int, int>> newMask;
  FILE* list = std::fopen(Form("%s.txt", outStem), "w");
  for (int ix = 1; ix <= n_eta; ++ix)
    for (int iy = 1; iy <= n_phi; ++iy) {
      const int m = mask.GetBinContent(ix, iy);
      if (m > 0) { ++nHot; inHot += counts->GetBinContent(ix, iy); }
      if (m < 0) { ++nCold; inCold += counts->GetBinContent(ix, iy); }
    }
  std::fprintf(list, "# mask_derive.C (algorithm of MakeTowerMask.C): %s, %s, |z| > %g in bands of two eta rows\n", mapFile, mapName, z_max);
  std::fprintf(list, "# %d hot and %d cold towers of %d, holding %.4f and %.4f of the %.0f photons\n", nHot, nCold, n_eta * n_phi,
               total > 0 ? inHot / total : 0., total > 0 ? inCold / total : 0., total);
  for (int ix = 1; ix <= n_eta; ++ix)
    for (int iy = 1; iy <= n_phi; ++iy) {
      const int m = mask.GetBinContent(ix, iy);
      if (!m) continue;
      newMask.insert({ix - 1, iy - 1});
      std::fprintf(list, "%d %d # %s, z = %.1f\n", ix - 1, iy - 1, m > 0 ? "hot" : "cold",
                   zvalues.GetBinContent((ix - 1) / eta_group + 1, iy));
    }
  std::fclose(list);
  std::cout << "map: " << total << " photons; mask: " << nHot << " hot (" << (total > 0 ? inHot / total : 0.) << " of the photons), "
            << nCold << " cold (" << (total > 0 ? inCold / total : 0.) << ")\n";
  {
    int fh = 0, fc = 0;
    for (int ix = 18; ix <= 79; ++ix)
      for (int iy = 1; iy <= n_phi; ++iy) { const int m = mask.GetBinContent(ix, iy); if (m > 0) ++fh; if (m < 0) ++fc; }
    std::cout << "  inside |eta| < 0.7 (ieta 17-78): " << fh << " hot, " << fc << " cold\n";
  }

  // ---------------- comparison with the old mask ----------------
  TH2I cmp("h_mask_compare", "1 = both, 2 = old only, 3 = new only;i#eta;i#phi", n_eta, -0.5, n_eta - 0.5, n_phi, -0.5, n_phi - 0.5);
  if (oldMaskFile && oldMaskFile[0]) {
    std::set<std::pair<int, int>> oldMask;
    std::ifstream om(oldMaskFile);
    std::string l;
    while (std::getline(om, l)) {
      if (l.empty() || l[0] == '#') continue;
      std::istringstream ss(l);
      int a, b;
      if (ss >> a >> b) oldMask.insert({a, b});
    }
    int both = 0, oldOnly = 0, newOnly = 0;
    double phOldOnly = 0, phNewOnly = 0;
    for (const auto& t : oldMask) {
      if (newMask.count(t)) { ++both; cmp.SetBinContent(t.first + 1, t.second + 1, 1); }
      else { ++oldOnly; cmp.SetBinContent(t.first + 1, t.second + 1, 2); phOldOnly += counts->GetBinContent(t.first + 1, t.second + 1); }
    }
    for (const auto& t : newMask)
      if (!oldMask.count(t)) { ++newOnly; cmp.SetBinContent(t.first + 1, t.second + 1, 3); phNewOnly += counts->GetBinContent(t.first + 1, t.second + 1); }
    std::cout << "Compared with " << oldMaskFile << " (" << oldMask.size() << " towers):\n"
              << "  in both " << both << ", old only " << oldOnly << " (" << (total > 0 ? phOldOnly / total : 0.)
              << " of the photons), new only " << newOnly << " (" << (total > 0 ? phNewOnly / total : 0.) << " of the photons)\n";
    // Version 2: the same inside |eta| < 0.7 (ieta 17-78), where the analysis photons are
    int fb = 0, fo = 0, fn = 0;
    for (const auto& t : oldMask) if (t.first >= 17 && t.first <= 78) { if (newMask.count(t)) ++fb; else ++fo; }
    for (const auto& t : newMask) if (t.first >= 17 && t.first <= 78 && !oldMask.count(t)) ++fn;
    std::cout << "  inside |eta| < 0.7 (ieta 17-78): in both " << fb << ", old only " << fo << ", new only " << fn << "\n";
  }

  TFile out(Form("%s.root", outStem), "RECREATE");
  counts->Write("h_tower_counts");
  zvalues.Write();
  mask.Write();
  cmp.Write();
  out.Close();

  TCanvas c1("c1", "", 1100, 700);
  c1.SetRightMargin(0.13);
  c1.SetLogz();
  counts->SetTitle("photon centre towers (common cuts);i#eta;i#phi");
  counts->Draw("colz");
  c1.Print(Form("%s_map.png", outStem));
  if (oldMaskFile && oldMaskFile[0]) {
    TCanvas c2("c2", "", 1100, 700);
    c2.SetRightMargin(0.13);
    cmp.SetMinimum(0);
    cmp.SetMaximum(3);
    cmp.Draw("colz");
    c2.Print(Form("%s_compare.png", outStem));
  }
  std::cout << "Wrote " << outStem << ".txt, .root and the PNGs\n";
}
