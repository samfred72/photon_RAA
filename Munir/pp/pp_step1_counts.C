// pp_step1_counts.C  Version 2 (2026-12-07): also the isolation energy of the tight and the non-tight candidates (the
//   stored R = 0.4 cone, data not scaled), weighted, per analysis E_T bin: h_iso_tight_2d and h_iso_nontight_2d (x = E_T,
//   y = isolation energy, -5 to 20 GeV in 0.05 GeV bins), for re-deriving the simulation isolation correction
//   (pp_iso_scan.C). Everything else unchanged.
// pp_step1_counts.C  Version 1
// Step P1 of the p+p reference: the ABCD counts of p+p DATA, following the PPG12 config_pj_pp_ppg12.yaml (version 2
// trees) and config_pj_pp_ppg12_v3.yaml (version 3 trees, the same analysis block) as the PPG12 histmakers apply it:
// PhotonJetReader.h (LoadPart), PhotonJetSelection.h (PassesRunAndTrigger, HasVertex, SelectPhoton, Classify,
// TriggerEffWeight) and RecoEffCalculator_TTreeReader.C (the spectra). Threshold source "formula", every number below
// is the config's.
//
//   events : 47289 <= run <= 54000, scaled trigger bit 30, finite |vtx_z| <= 60 cm
//   photons: -0.7 < eta < 0.7 (strict), ET >= 5 GeV, not flagged by pho_ppg12_tower_mask_state (PPG12's mask)
//            weight 1 / eps_L1(ET), eps_L1 = p0 exp(-exp(-(ET - mu)/beta)), p0 = 1, mu = -2.04, beta = 3.33
//   common : pho_npb_score > 0.5, 0 < e11/e33 < 0.98, wphi/weta > 0, weta < 2        (shower view of the ID model, H70)
//   tight  : 0 < weta < 1, 0 < wphi < 1, 0.6 < et1 < 1, 0 < et2,et3,et4 < 1, 0 < e11/e33 < 1, 0.8 < e32/e35 < 1,
//            0.815625 - 0.0015625 ET < bdt < 1
//   non-tight: the windows 0 < weta,wphi < 1, 0 < e11/e33 < 1, 0.8 < e32/e35 < 1, 0.6 < et1 < 1, 0 < et4 < 1, and
//            0.7333333333333333 - 0.01333333333333333 ET < bdt < 0.684375 + 0.0015625 ET, and weta or bdt fails the
//            tight cut (weta_on = bdt_on = 1, n_nt_fail = 0); never tight
//   isolation: the stored R = 0.4 topo-cluster cone (isow_cone_sum at radius 0.4), data not scaled:
//            isolated -20 < iso < 0.490 + 0.037 ET, non-isolated 0.490 + 0.037 ET + 0.8 < iso < 20
//   ABCD   : A tight iso, B tight non-iso, C non-tight iso, D non-tight non-iso
// Histograms in the Au+Au bins (common/Binning.h), weighted: h_all_cluster_0, h_common_cluster_0,
// h_tight_cluster_0, h_tight_iso_cluster_0, h_tight_noniso_cluster_0, h_nontight_iso_cluster_0,
// h_nontight_noniso_cluster_0, and h_vertexz. Compare with the reference spectrum_data_pj_pp_ppg12[_v3].root (compare_hists.C).
//
// Usage (tcsh), from ~/isoPhotonAuAu:
//   root -l -b -q 'pp/pp_step1_counts.C("lists/pp_v3/47582.list","output/pp_test.root")'

#include <TChain.h>
#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TObjString.h>
#include <TTreeReader.h>
#include <TTreeReaderArray.h>
#include <TTreeReaderValue.h>

#include <cmath>
#include <cstring>
#include <fstream>
#include <iostream>
#include <map>
#include <memory>
#include <string>
#include <vector>
#include "../common/Binning.h"

namespace pp1 {
// The metadata is JSON; a double is stored as {"f64": bits}.
inline double f64(const std::string& e)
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
// The elements of the top-level array of "key", as raw text.
inline std::vector<std::string> jsonElements(const std::string& js, const std::string& key)
{
  std::vector<std::string> out;
  const size_t k = js.find("\"" + key + "\"");
  if (k == std::string::npos) return out;
  const size_t open = js.find('[', k);
  if (open == std::string::npos) return out;
  int depth = 0;
  bool inStr = false;
  size_t start = open + 1;
  for (size_t i = open + 1; i < js.size(); ++i) {
    const char ch = js[i];
    if (ch == '"' && js[i - 1] != '\\') inStr = !inStr;
    if (inStr) continue;
    if (ch == '{' || ch == '[') ++depth;
    else if (ch == '}') --depth;
    else if (ch == ']') {
      if (depth == 0) { if (i > start) out.push_back(js.substr(start, i - start)); break; }
      --depth;
    } else if (ch == ',' && depth == 0) { out.push_back(js.substr(start, i - start)); start = i + 1; }
  }
  return out;
}
inline std::string unquote(std::string s)
{
  const size_t a = s.find('"'), z = s.rfind('"');
  return (a != std::string::npos && z > a) ? s.substr(a + 1, z - a - 1) : s;
}
// The string value of "key": "value"
inline std::string jsonString(const std::string& js, const std::string& key)
{
  const size_t k = js.find("\"" + key + "\"");
  if (k == std::string::npos) return "";
  const size_t colon = js.find(':', k + key.size() + 2);
  const size_t a = js.find('"', colon), z = js.find('"', a + 1);
  return (a == std::string::npos || z == std::string::npos) ? "" : js.substr(a + 1, z - a - 1);
}
// Cone index of radius R and shower-view index of the ID model in one file: false if the file has no layout.
inline bool layout(TFile* f, double R, int& isoAt, int& viewAt, int& nRadii, int& nViews)
{
  auto* s = f ? dynamic_cast<TObjString*>(f->Get("meta/constants")) : nullptr;
  if (!s) return false;
  const std::string js = s->GetString().Data();
  const auto radii = jsonElements(js, "isolationWitnesses.radius");
  const auto views = jsonElements(js, "showerViews.definition_name");
  const std::string model = jsonString(js, "models.shower_definition_id");
  if (radii.empty() || views.empty() || model.empty()) return false;
  isoAt = viewAt = -1;
  for (size_t i = 0; i < radii.size(); ++i) if (std::fabs(f64(radii[i]) - R) < 1e-6) isoAt = (int)i;
  for (size_t i = 0; i < views.size(); ++i) if (unquote(views[i]) == model) viewAt = (int)i;
  nRadii = (int)radii.size();
  nViews = (int)views.size();
  return isoAt >= 0 && viewAt >= 0;
}
}  // namespace pp1

void pp_step1_counts(const char* listFile, const char* outFile = "pp_step1.root", long long maxEvents = -1)
{
  // ---------------- config_pj_pp_ppg12.yaml ----------------
  const int    kRunMin = 47289, kRunMax = 54000, kTrigBit = 30;
  const double kVtxMax = 60.0, kEtaMax = 0.7, kMinEt = 5.0, kCone = 0.4;
  const double kTrigP0 = 1.000, kTrigMu = -2.04, kTrigBeta = 3.33;
  const double kIsoB = 0.490, kIsoS = 0.037, kIsoMin = -20.0, kNonIsoShift = 0.8, kNonIsoMax = 20.0;
  const double kTBdtA = 0.815625, kTBdtB = -0.0015625, kTBdtMax = 1.0;
  const double kNtMinA = 0.7333333333333333, kNtMinB = -0.01333333333333333, kNtMaxA = 0.684375, kNtMaxB = 0.0015625;
  const double* edges = bins::reco().data();   // the Au+Au bins (common/Binning.h)
  const int nBins = (int)bins::reco().size() - 1;

  // ---------------- input ----------------
  TChain chain("eventTree");
  std::ifstream in(listFile);
  std::string line;
  int nFiles = 0;
  while (std::getline(in, line)) {
    if (line.empty() || line[0] == '#') continue;
    chain.Add(line.c_str());
    ++nFiles;
  }
  std::cout << "Files: " << nFiles << ", entries: " << chain.GetEntries() << "\n";
  if (nFiles == 0) { std::cout << "ERROR: empty list\n"; return; }

  TTreeReader r(&chain);
  TTreeReaderValue<int>                run(r, "evt_run");
  TTreeReaderValue<unsigned long long> trigScaled(r, "trig_scaled");
  TTreeReaderValue<double>             vtxZ(r, "vtx_z");
  TTreeReaderArray<double> et(r, "pho_et"), eta(r, "pho_eta"), bdt(r, "pho_bdt_score"), npb(r, "pho_npb_score");
  TTreeReaderArray<int>    masked(r, "pho_ppg12_tower_mask_state");
  TTreeReaderArray<double> cone(r, "isow_cone_sum");
  TTreeReaderArray<double> weta(r, "shv_weta_cogx"), wphi(r, "shv_wphi_cogx"), e11e33(r, "shv_e11_over_e33"), e32e35(r, "shv_e32_over_e35");
  TTreeReaderArray<double> et1(r, "shv_et1"), et2(r, "shv_et2"), et3(r, "shv_et3"), et4(r, "shv_et4");

  // ---------------- output ----------------
  TFile fout(outFile, "RECREATE");
  auto book = [&](const char* name) {
    TH1D* h = new TH1D(name, "-0.7 < eta < 0.7;Photon E_{T} [GeV];Weighted photons", nBins, edges);
    h->Sumw2();
    return h;
  };
  TH1D* hAll = book("h_all_cluster_0");
  TH1D* hCommon = book("h_common_cluster_0");
  TH1D* hTight = book("h_tight_cluster_0");
  const char* regName[4] = {"h_tight_iso_cluster_0", "h_tight_noniso_cluster_0", "h_nontight_iso_cluster_0", "h_nontight_noniso_cluster_0"};
  TH1D* hReg[4];
  for (int k = 0; k < 4; ++k) hReg[k] = book(regName[k]);
  TH1D* hVz = new TH1D("h_vertexz", "selected events;vertex z [cm];events", 120, -60, 60);
  TH2D* hIsoT = new TH2D("h_iso_tight_2d", "tight;Photon E_{T} [GeV];E_{T}^{iso} [GeV]", nBins, edges, 500, -5, 20);
  TH2D* hIsoNT = new TH2D("h_iso_nontight_2d", "non-tight;Photon E_{T} [GeV];E_{T}^{iso} [GeV]", nBins, edges, 500, -5, 20);
  hIsoT->Sumw2();
  hIsoNT->Sumw2();
  TH1D* hRaw[4];   // the same regions, unweighted, for the trigger-weight check
  for (int k = 0; k < 4; ++k) hRaw[k] = new TH1D(Form("%s_unweighted", regName[k]), "unweighted;Photon E_{T} [GeV];photons", nBins, edges);

  std::map<std::string, long long> ev, ph;
  const char* evSteps[] = {"all", "run 47289-54000", "scaled bit 30", "finite |z|<=60"};
  const char* phSteps[] = {"candidates", "eta", "ET>=5", "PPG12 mask", "common", "tight", "non-tight", "region"};

  int curTree = -1, isoAt = -1, viewAt = -1, nRadii = 0, nViews = 0;
  bool haveLayout = false;
  long long noLayout = 0, badLength = 0, n = 0;
  while (r.Next()) {
    if (maxEvents > 0 && n >= maxEvents) break;
    ++n;
    if (chain.GetTreeNumber() != curTree) {   // a new file: its array layout
      curTree = chain.GetTreeNumber();
      int a, b, c, d;
      if (pp1::layout(chain.GetFile(), kCone, a, b, c, d)) { isoAt = a; viewAt = b; nRadii = c; nViews = d; haveLayout = true; }
    }
    ev["all"]++;
    if (*run < kRunMin || *run > kRunMax) continue;
    ev["run 47289-54000"]++;
    if (!((*trigScaled >> kTrigBit) & 1ULL)) continue;
    ev["scaled bit 30"]++;
    if (!std::isfinite(*vtxZ) || std::fabs(*vtxZ) > kVtxMax) continue;
    ev["finite |z|<=60"]++;
    hVz->Fill(*vtxZ);

    const size_t np = et.GetSize();
    if (np == 0) continue;
    if (!haveLayout) { ++noLayout; continue; }
    if (cone.GetSize() != np * nRadii || et1.GetSize() != np * nViews) { ++badLength; continue; }

    for (size_t i = 0; i < np; ++i) {
      ph["candidates"]++;
      if (!(std::isfinite(eta[i]) && eta[i] > -kEtaMax && eta[i] < kEtaMax)) continue;
      ph["eta"]++;
      const double E = et[i];
      if (!(E >= kMinEt)) continue;
      ph["ET>=5"]++;
      if (masked[i] > 0) continue;
      ph["PPG12 mask"]++;
      const double eps = kTrigP0 * std::exp(-std::exp(-(E - kTrigMu) / kTrigBeta));
      const double w = 1.0 / eps;
      hAll->Fill(E, w);

      const size_t v = nViews * i + viewAt;
      const double we = weta[v], wp = wphi[v];
      const double wr = (we != 0) ? wp / we : 0.0;
      if (!(npb[i] > 0.5 && e11e33[v] > 0 && e11e33[v] < 0.98 && wr > 0 && we < 2.0)) continue;
      ph["common"]++;
      hCommon->Fill(E, w);

      // tight
      const bool wW = we > 0 && we < 1.0, wP = wp > 0 && wp < 1.0, wE1 = et1[v] > 0.6 && et1[v] < 1.0;
      const bool wE2 = et2[v] > 0 && et2[v] < 1, wE3 = et3[v] > 0 && et3[v] < 1, wE4 = et4[v] > 0 && et4[v] < 1;
      const bool wE11 = e11e33[v] > 0 && e11e33[v] < 1, wE32 = e32e35[v] > 0.8 && e32e35[v] < 1;
      const bool wB = bdt[i] > kTBdtA + kTBdtB * E && bdt[i] < kTBdtMax;
      const bool tight = wW && wP && wE1 && wE2 && wE3 && wE11 && wE32 && wE4 && wB;
      // non-tight
      const bool ntWin = we > 0 && we < 1 && wp > 0 && wp < 1 && e11e33[v] > 0 && e11e33[v] < 1 && e32e35[v] > 0.8 && e32e35[v] < 1 &&
                         et1[v] > 0.6 && et1[v] < 1 && et4[v] > 0 && et4[v] < 1;
      const bool inBand = bdt[i] > kNtMinA + kNtMinB * E && bdt[i] < kNtMaxA + kNtMaxB * E;
      const int nfail = (!wW ? 1 : 0) + (!wB ? 1 : 0);   // weta_on = bdt_on = 1, the others 0
      const bool nontight = !tight && ntWin && inBand && nfail > 0;
      if (tight) { ph["tight"]++; hTight->Fill(E, w); }
      if (nontight) ph["non-tight"]++;
      if (!tight && !nontight) continue;

      // isolation (data: the stored cone as it is)
      const double iso = cone[nRadii * i + isoAt];
      (tight ? hIsoT : hIsoNT)->Fill(E, iso, w);
      const double cut = kIsoB + kIsoS * E;
      const bool isoPass = iso > kIsoMin && iso < cut;
      const bool nonIso = iso > cut + kNonIsoShift && iso < kNonIsoMax;
      int k = -1;
      if (tight && isoPass) k = 0;
      else if (tight && nonIso) k = 1;
      else if (nontight && isoPass) k = 2;
      else if (nontight && nonIso) k = 3;
      if (k < 0) continue;
      ph["region"]++;
      hReg[k]->Fill(E, w);
      hRaw[k]->Fill(E);
    }
  }

  // ---------------- report ----------------
  std::cout << "\nEvent cut flow\n";
  for (auto s : evSteps) std::cout << Form("  %-20s %12lld\n", s, ev[s]);
  std::cout << "\nPhoton cut flow\n";
  for (auto s : phSteps) std::cout << Form("  %-20s %12lld\n", s, ph[s]);
  std::cout << "\nWeighted ABCD counts (1/eps_L1), bins " << edges[0] << "-" << edges[nBins] << " GeV\n  bin          A          B          C          D\n";
  for (int b = 1; b <= nBins; ++b) {
    std::cout << Form("  %2.0f-%2.0f", edges[b - 1], edges[b]);
    for (int k = 0; k < 4; ++k) std::cout << Form(" %10.2f", hReg[k]->GetBinContent(b));
    std::cout << "\n";
  }
  if (noLayout) std::cout << "WARNING: " << noLayout << " events with photons before any file with a layout were skipped\n";
  if (badLength) std::cout << "WARNING: " << badLength << " events with arrays of unexpected length were skipped\n";
  fout.Write();
  fout.Close();
}
