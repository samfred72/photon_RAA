// pp_step2_sim.C  Version 4 (2026-12-07): the simulation isolation correction iso x a + b is now two arguments, isoScale and
//   isoShift (default a = 1.2, b = 0.1 as PPG12, so every earlier call gives the same output); Sam's (1.0, 0.1) is the variant.
// pp_step2_sim.C  Version 3 (2026-12-07): also h_iso_tight_signal_2d, the isolation energy of the tight candidates matched to
//   a fiducial prompt truth photon BEFORE the simulation correction (raw stored R = 0.4 cone), weighted, x = E_T (analysis
//   bins), y = isolation energy (-5 to 20 GeV, 0.05 GeV bins), for re-deriving the correction (pp_iso_scan.C). The
//   correction itself (iso x 1.2 + 0.1) and every other histogram are unchanged.
// pp_step2_sim.C  Version 2 (2026-11-28): also the energy resolution of the simulation, for re-deriving sigma_MC of the
// smearing: h_res_matched_0 and h_res_tightiso_0, x = truth pT (1 GeV bins, 8-40), y = cluster ET / truth pT (unsmeared),
// for matched candidates (any class) and for region-A matched candidates, weighted. Fitted by res_fit.C.
// Version 1: the histograms of PPG12 PhotonXsec.C inputs (unchanged).
// Step P2 of the p+p reference: the p+p SIGNAL simulation (photon-jet samples, single and double interaction), following
// the PPG12 config_pj_pp_ppg12.yaml / _v3.yaml as the PPG12 histmakers apply it (PhotonJetReader.h AssignSample, PhotonJetIO.h
// Job::Weight and Prior, TruthVertexReweightLoader.h, PhotonJetSelection.h InSampleWindow, SelectPhoton, Classify,
// MakeResponse, InitRandom, RecoEffCalculator_TTreeReader.C truth loop). It writes the histograms PPG12 PhotonXsec.C reads
// from the signal simulation, with the PPG12 names (suffix _0), to be compared with spectrum_sim_signal_pj_pp_ppg12[_v3].root.
//
//   sample : meta/source "sample" (run28_photonjet5/10/20[_double]) -> CrossSectionWeights.h: weight (float) photonNcross /
//            photon20cross, window on the leading prompt truth photon (class 1 or 2, any eta): photon5 [0,14), photon10
//            [14,22), photon20 [22,200); double interaction when meta/source "si_di_role" is "DI"
//   weight : sample weight x sum over periods (0mrad: 0.733358, SI 0.776; 1p5mrad: 0.266642, SI 0.921) of
//            lumi_fraction x (SI or 1 - SI) x w(z_truth) w(z_mb) of that period's h_w_iterative (float, as the loader:
//            1 for a sentinel z <= -9000 or non-finite, 0 outside the axis, interpolated, 0 if not positive)
//   truth  : fiducial = -0.7 < eta < 0.7, truth isolation (R = 0.3) < 4 GeV, prompt class 1 or 2
//            h_truth_pT (every in-window event), h_truth_pT_vertexcut (finite |z| <= 60), h_truth_pT_selected (selected)
//   photons: as P1 (eta, ET >= 5, PPG12 mask, common, tight, non-tight), no trigger weight, isolation of the stored R = 0.4
//            cone scaled for simulation: iso x 1.2 + 0.1
//   match  : pho_assoc_state == 2 -> pho_assoc_truthpho
//   stages : reconstructed (a matched candidate), isolated (a matched candidate passing isolation), identified (region A)
//   signal : matched with 0 < truth pT < 1000 and 15 < ET < 34 (strict) -> h_<region>_cluster_signal_0, h_tight/all_cluster_signal_0
//   response: region A matched, 0 < pT < 1000, reco = ET + sigma_extra(pT) pT g, 15 < reco < 34 (the Au+Au bins); weight x prior(pT) with
//            prior = ([0]+[1]x+[3]x^2)/(1+[2]x+[4]x^2) at x = clamp(pT, 10, 30); h_truth_pT_in_range without the prior
//            g: one standard normal per photon of every row, TRandom3(42 x 1000003 + hash + 1), hash = TString(canonical
//            path of the part).Hash(), a new generator per part
// The RooUnfoldResponse and eff_vertex are built after the merge (P3), from h_pT_reco_response_0, h_pT_truth_response_0,
// h_response_full_0 and h_truth_pT_vertexcut_0 / h_truth_pT_0, as PPG12 FinalizeMerged.C does.
//
// Usage (tcsh), from ~/isoPhotonAuAu:
//   root -l -b -q 'pp/pp_step2_sim.C("lists/pp_sim_v3/chunk_0000.list","output/pp_v3/pp_step2/chunk_0000.root")'

#include <TChain.h>
#include <TF1.h>
#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TObjString.h>
#include <TRandom3.h>
#include <TString.h>
#include <TTreeReader.h>
#include <TTreeReaderArray.h>
#include <TTreeReaderValue.h>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <memory>
#include <string>
#include <vector>
#include "../common/Binning.h"

namespace pp2 {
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
inline std::string jsonString(const std::string& js, const std::string& key)
{
  const size_t k = js.find("\"" + key + "\"");
  if (k == std::string::npos) return "";
  const size_t colon = js.find(':', k + key.size() + 2);
  const size_t a = js.find('"', colon), z = js.find('"', a + 1);
  return (a == std::string::npos || z == std::string::npos) ? "" : js.substr(a + 1, z - a - 1);
}
inline std::string meta(TFile* f, const char* name)
{
  auto* s = f ? dynamic_cast<TObjString*>(f->Get(Form("meta/%s", name))) : nullptr;
  return s ? std::string(s->GetString().Data()) : std::string();
}
inline bool layout(TFile* f, double R, int& isoAt, int& viewAt, int& nRadii, int& nViews)
{
  const std::string js = meta(f, "constants");
  if (js.empty()) return false;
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
// CrossSectionWeights.h (PPG12 namespace), photon samples: weight in float, window [low, high)
struct Sample { float weight; double low, high; bool valid; };
inline Sample photonSample(std::string name)
{
  constexpr float photon5cross = 146359.3f, photon10cross = 6944.675f, photon20cross = 130.4461f;
  if (name.rfind("run28_", 0) == 0) name = name.substr(6);
  if (name.rfind("photonjet", 0) == 0) name = "photon" + name.substr(9);
  if (name == "photon5" || name == "photon5_double" || name == "photon5_nom") return {photon5cross / photon20cross, 0, 14, true};
  if (name == "photon10" || name == "photon10_double" || name == "photon10_nom") return {photon10cross / photon20cross, 14, 22, true};
  if (name == "photon20" || name == "photon20_double" || name == "photon20_nom") return {1.0f, 22, 200, true};
  return {0.f, 0, 0, false};
}
// TruthVertexReweightLoader.h
constexpr float kSentinel = -9000.0f;
inline float tvw(TH1* h, float z)
{
  if (!std::isfinite(z) || z <= kSentinel) return 1.0f;
  if (z < h->GetXaxis()->GetXmin() || z > h->GetXaxis()->GetXmax()) return 0.0f;
  float w = h->Interpolate(z);
  return (std::isfinite(w) && w > 0.0f) ? w : 0.0f;
}
inline float tvw(TH1* h, float zh, float zmb) { return tvw(h, zh) * tvw(h, zmb); }
inline double sigmaExtraFrac(double pt)
{
  if (pt <= 0) return 0.0;
  const double sd2 = (0.15 * 0.15) / pt + (0.05 * 0.05) / (pt * pt) + 0.05 * 0.05;
  const double sm2 = (0.185 * 0.185) / pt + (0.000 * 0.000) / (pt * pt) + 0.040 * 0.040;
  return (sd2 > sm2) ? std::sqrt(sd2 - sm2) : 0.0;
}
}  // namespace pp2

void pp_step2_sim(const char* listFile, const char* outFile = "pp_step2.root", long long maxEvents = -1, double isoScale = 1.2,
                  double isoShift = 0.1)
{
  // ---------------- config_pj_pp_ppg12.yaml ----------------
  const double kVtxMax = 60.0, kEtaMax = 0.7, kMinEt = 5.0, kCone = 0.4, kTruthIsoMax = 4.0;
  const double kIsoScale = isoScale, kIsoShift = isoShift;   // PPG12: 1.2, 0.1
  std::cout << "simulation isolation correction: iso x " << kIsoScale << " + " << kIsoShift << " GeV\n";
  const double kIsoB = 0.490, kIsoS = 0.037, kIsoMin = -20.0, kNonIsoShift = 0.8, kNonIsoMax = 20.0;
  const double kTBdtA = 0.815625, kTBdtB = -0.0015625, kTBdtMax = 1.0;
  const double kNtMinA = 0.7333333333333333, kNtMinB = -0.01333333333333333, kNtMaxA = 0.684375, kNtMaxB = 0.0015625;
  const unsigned int kSeed = 42;
  const std::vector<double> reco = bins::reco(), truthB = bins::truth();   // the Au+Au bins (common/Binning.h)
  struct Period { double lumi, single; std::string file; TH1* h; };
  // truth-vertex reweighting files of the two crossing-angle periods: <ISO_PP_VTXW_DIR>/0mrad/reweight.root and
  // <ISO_PP_VTXW_DIR>/1p5mrad/reweight.root (the folder is set in config/analysis.csh)
  const char* vtxwDir = std::getenv("ISO_PP_VTXW_DIR");
  if (!vtxwDir || !vtxwDir[0]) { std::cout << "ERROR: ISO_PP_VTXW_DIR (folder of the truth-vertex reweighting files) is not set\n"; return; }
  const std::string vtxw(vtxwDir);
  std::vector<Period> periods = {
    {0.733358, 0.776, vtxw + "/0mrad/reweight.root", nullptr},
    {0.266642, 0.921, vtxw + "/1p5mrad/reweight.root", nullptr}};
  for (auto& p : periods) {
    std::unique_ptr<TFile> f(TFile::Open(p.file.c_str()));
    TH1* h = f ? dynamic_cast<TH1*>(f->Get("h_w_iterative")) : nullptr;
    if (!h) { std::cout << "ERROR: no h_w_iterative in " << p.file << "\n"; return; }
    p.h = (TH1*)h->Clone();
    p.h->SetDirectory(nullptr);
    std::cout << "Truth-vertex reweight " << p.file << ": " << p.h->GetNbinsX() << " bins\n";
  }
  TF1 prior("pp_prior", "([0] + [1]*x + [3]*x*x) / (1 + [2]*x + [4]*x*x)", 0, 100);
  const double priorPar[5] = {4.05592, -0.984728, -0.478818, 0.0723232, 0.0522681};
  for (int i = 0; i < 5; ++i) prior.SetParameter(i, priorPar[i]);
  auto inRange = [](double v, const std::vector<double>& e) { return v > e.front() && v < e.back(); };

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
  TTreeReaderValue<double> vtxZ(r, "vtx_z"), truthVz(r, "truth_vtx_z"), truthMbVz(r, "truth_mbvtx_z");
  TTreeReaderArray<double> et(r, "pho_et"), eta(r, "pho_eta"), bdt(r, "pho_bdt_score"), npb(r, "pho_npb_score");
  TTreeReaderArray<int>    masked(r, "pho_ppg12_tower_mask_state"), assocState(r, "pho_assoc_state"), assocTruth(r, "pho_assoc_truthpho");
  TTreeReaderArray<double> cone(r, "isow_cone_sum");
  TTreeReaderArray<double> weta(r, "shv_weta_cogx"), wphi(r, "shv_wphi_cogx"), e11e33(r, "shv_e11_over_e33"), e32e35(r, "shv_e32_over_e35");
  TTreeReaderArray<double> et1(r, "shv_et1"), et2(r, "shv_et2"), et3(r, "shv_et3"), et4(r, "shv_et4");
  TTreeReaderArray<double> tpt(r, "truthpho_pt"), teta(r, "truthpho_eta"), tiso(r, "truthpho_truth_isolation_r03");
  TTreeReaderArray<int>    tclass(r, "truthpho_prompt_class");

  // ---------------- output ----------------
  TFile fout(outFile, "RECREATE");
  auto book = [&](const char* name, const std::vector<double>& e, const char* ax) {
    TH1D* h = new TH1D(name, Form("-0.7 < eta < 0.7;%s;Weighted photons", ax), e.size() - 1, e.data());
    h->Sumw2();
    return h;
  };
  const char* recoAx = "Photon E_{T} [GeV]";
  const char* truthAx = "Truth photon p_{T} [GeV]";
  TH1D* hTruth = book("h_truth_pT_0", truthB, truthAx);
  TH1D* hTruthVtx = book("h_truth_pT_vertexcut_0", truthB, truthAx);
  TH1D* hTruthSel = book("h_truth_pT_selected_0", truthB, truthAx);
  TH1D* hReco = book("h_truth_pT_reconstructed_0", truthB, truthAx);
  TH1D* hIsoT = book("h_truth_pT_isolated_0", truthB, truthAx);
  TH1D* hIdT = book("h_truth_pT_identified_0", truthB, truthAx);
  TH1D* hInRange = book("h_truth_pT_in_range_0", truthB, truthAx);
  TH1D* hRespReco = book("h_pT_reco_response_0", reco, recoAx);
  TH1D* hRespTruth = book("h_pT_truth_response_0", truthB, truthAx);
  TH2D* hResp = new TH2D("h_response_full_0", "-0.7 < eta < 0.7;Reco E_{T} [GeV];Truth p_{T} [GeV]", reco.size() - 1, reco.data(), truthB.size() - 1, truthB.data());
  hResp->Sumw2();
  TH2D* hResM = new TH2D("h_res_matched_0", "matched candidates;truth p_{T} [GeV];E_{T}^{cluster} / p_{T}^{truth}", 32, 8, 40, 400, 0.5, 1.5);
  TH2D* hResA = new TH2D("h_res_tightiso_0", "region-A matched candidates;truth p_{T} [GeV];E_{T}^{cluster} / p_{T}^{truth}", 32, 8, 40, 400, 0.5, 1.5);
  hResM->Sumw2();
  hResA->Sumw2();
  TH2D* hIsoSig = new TH2D("h_iso_tight_signal_2d", "tight, matched prompt (raw cone, no correction);Photon E_{T} [GeV];E_{T}^{iso} [GeV]",
                           reco.size() - 1, reco.data(), 500, -5, 20);
  hIsoSig->Sumw2();
  TH1D* hAll = book("h_all_cluster_0", reco, recoAx);
  TH1D* hCommon = book("h_common_cluster_0", reco, recoAx);
  TH1D* hTight = book("h_tight_cluster_0", reco, recoAx);
  TH1D* hAllSig = book("h_all_cluster_signal_0", reco, recoAx);
  TH1D* hTightSig = book("h_tight_cluster_signal_0", reco, recoAx);
  const char* reg[4] = {"tight_iso", "tight_noniso", "nontight_iso", "nontight_noniso"};
  TH1D *hReg[4], *hSig[4];
  for (int k = 0; k < 4; ++k) {
    hReg[k] = book(Form("h_%s_cluster_0", reg[k]), reco, recoAx);
    hSig[k] = book(Form("h_%s_cluster_signal_0", reg[k]), reco, recoAx);
  }

  struct Cand { double et; int truth; double draw; bool isoPass, tight, nontight; int region; };
  std::map<std::string, long long> cnt;
  int curTree = -1, isoAt = -1, viewAt = -1, nRadii = 0, nViews = 0;
  bool haveLayout = false, di = false;
  pp2::Sample sample{0.f, 0, 0, false};
  std::unique_ptr<TRandom3> rng;
  std::vector<double> draws;
  long long n = 0, badLength = 0, noLayout = 0;
  while (r.Next()) {
    if (maxEvents > 0 && n >= maxEvents) break;
    ++n;
    if (chain.GetTreeNumber() != curTree) {   // a new part: layout, sample, generator
      curTree = chain.GetTreeNumber();
      TFile* f = chain.GetFile();
      int a, b, c, d;
      if (pp2::layout(f, kCone, a, b, c, d)) { isoAt = a; viewAt = b; nRadii = c; nViews = d; haveLayout = true; }
      const std::string src = pp2::meta(f, "source");
      sample = pp2::photonSample(pp2::jsonString(src, "sample"));
      di = pp2::jsonString(src, "si_di_role") == "DI";
      if (!sample.valid) { std::cout << "ERROR: unknown or non-photon sample '" << pp2::jsonString(src, "sample") << "' in " << f->GetName() << "\n"; return; }
      const std::string canonical = std::filesystem::canonical(chain.GetCurrentFile()->GetName()).string();
      const UInt_t id = TString(canonical.c_str()).Hash();
      rng = std::make_unique<TRandom3>(kSeed * 1000003u + id + 1u);
      if (curTree < 2) std::cout << "  part " << canonical << ": sample " << pp2::jsonString(src, "sample") << (di ? " (DI)" : " (SI)")
                                 << ", weight " << sample.weight << ", hash " << id << "\n";
      cnt[di ? "parts DI" : "parts SI"]++;
    }
    // one standard normal per photon of every row, before any cut (InitRandom)
    draws.assign(et.GetSize(), 0.);
    for (size_t i = 0; i < et.GetSize(); ++i) draws[i] = rng->Gaus(0., 1.);
    cnt["rows"]++;

    // sample window on the leading prompt truth photon (class 1 or 2, any eta)
    double leading = -1;
    for (size_t t = 0; t < tpt.GetSize(); ++t)
      if (tclass[t] == 1 || tclass[t] == 2) leading = std::max(leading, tpt[t]);
    if (!(leading >= sample.low && leading < sample.high)) continue;
    cnt["in window"]++;

    // weight
    double blend = 0;
    for (const auto& p : periods) {
      const double fraction = di ? 1 - p.single : p.single;
      blend += p.lumi * fraction * pp2::tvw(p.h, (float)*truthVz, (float)*truthMbVz);
    }
    const double w = (double)sample.weight * blend;

    // truth photons before the event selection
    auto fiducial = [&](size_t t) {
      return std::isfinite(teta[t]) && teta[t] > -kEtaMax && teta[t] < kEtaMax && tiso[t] < kTruthIsoMax && (tclass[t] == 1 || tclass[t] == 2);
    };
    const bool hasVtx = std::isfinite(*vtxZ) && std::fabs(*vtxZ) <= kVtxMax;
    for (size_t t = 0; t < tpt.GetSize(); ++t) {
      if (!fiducial(t)) continue;
      hTruth->Fill(tpt[t], w);
      if (hasVtx) hTruthVtx->Fill(tpt[t], w);
    }
    if (!hasVtx) continue;
    cnt["selected"]++;

    // candidates
    std::vector<Cand> cands;
    const size_t np = et.GetSize();
    if (np > 0 && !haveLayout) { ++noLayout; continue; }
    if (np > 0 && (cone.GetSize() != np * nRadii || et1.GetSize() != np * nViews)) { ++badLength; continue; }
    for (size_t i = 0; i < np; ++i) {
      const double E = et[i];
      if (!(std::isfinite(eta[i]) && eta[i] > -kEtaMax && eta[i] < kEtaMax) || !(E >= kMinEt) || masked[i] > 0) continue;
      Cand k{E, (assocState[i] == 2) ? assocTruth[i] : -1, draws[i], false, false, false, -1};
      hAll->Fill(E, w);
      // isolation, set before the common cuts as Classify does
      const double iso = cone[nRadii * i + isoAt] * kIsoScale + kIsoShift;
      const double cut = kIsoB + kIsoS * E;
      k.isoPass = iso > kIsoMin && iso < cut;
      const bool nonIso = iso > cut + kNonIsoShift && iso < kNonIsoMax;
      const size_t v = nViews * i + viewAt;
      const double we = weta[v], wp = wphi[v];
      const double wr = (we != 0) ? wp / we : 0.0;
      const bool common = npb[i] > 0.5 && e11e33[v] > 0 && e11e33[v] < 0.98 && wr > 0 && we < 2.0;
      if (common) {
        hCommon->Fill(E, w);
        const bool wW = we > 0 && we < 1.0, wP = wp > 0 && wp < 1.0, wE1 = et1[v] > 0.6 && et1[v] < 1.0;
        const bool wE2 = et2[v] > 0 && et2[v] < 1, wE3 = et3[v] > 0 && et3[v] < 1, wE4 = et4[v] > 0 && et4[v] < 1;
        const bool wE11 = e11e33[v] > 0 && e11e33[v] < 1, wE32 = e32e35[v] > 0.8 && e32e35[v] < 1;
        const bool wB = bdt[i] > kTBdtA + kTBdtB * E && bdt[i] < kTBdtMax;
        k.tight = wW && wP && wE1 && wE2 && wE3 && wE11 && wE32 && wE4 && wB;
        const bool ntWin = we > 0 && we < 1 && wp > 0 && wp < 1 && e11e33[v] > 0 && e11e33[v] < 1 && e32e35[v] > 0.8 && e32e35[v] < 1 &&
                           et1[v] > 0.6 && et1[v] < 1 && et4[v] > 0 && et4[v] < 1;
        const bool inBand = bdt[i] > kNtMinA + kNtMinB * E && bdt[i] < kNtMaxA + kNtMaxB * E;
        k.nontight = !k.tight && ntWin && inBand && ((!wW ? 1 : 0) + (!wB ? 1 : 0)) > 0;
        if (k.tight) hTight->Fill(E, w);
        if (k.tight && k.truth >= 0 && k.truth < (int)tpt.GetSize() && fiducial(k.truth))
          hIsoSig->Fill(E, cone[nRadii * i + isoAt], w);   // raw cone, before iso x a + b
        if (k.tight && k.isoPass) k.region = 0;
        else if (k.tight && nonIso) k.region = 1;
        else if (k.nontight && k.isoPass) k.region = 2;
        else if (k.nontight && nonIso) k.region = 3;
        if (k.region >= 0) hReg[k.region]->Fill(E, w);
      }
      cands.push_back(k);
    }

    // truth loop: efficiencies, signal, response
    for (size_t t = 0; t < tpt.GetSize(); ++t) {
      if (!fiducial(t)) continue;
      const double pt = tpt[t];
      hTruthSel->Fill(pt, w);
      bool reconstructed = false, isolated = false, identified = false;
      for (auto& k : cands) {
        if (k.truth != (int)t) continue;
        reconstructed = true;
        hResM->Fill(pt, k.et / pt, w);
        if (k.region == 0) hResA->Fill(pt, k.et / pt, w);
        isolated |= k.isoPass;
        identified |= k.region == 0;
        if (inRange(pt, truthB) && inRange(k.et, reco)) {
          hAllSig->Fill(k.et, w);
          if (k.tight) hTightSig->Fill(k.et, w);
          if (k.region >= 0) hSig[k.region]->Fill(k.et, w);
        }
        // response (MakeResponse)
        if (k.region != 0 || !inRange(pt, truthB)) continue;
        const double recoEt = k.et + pp2::sigmaExtraFrac(pt) * pt * k.draw;
        if (!inRange(recoEt, reco)) continue;
        const double pw = prior.Eval(std::clamp(pt, 10.0, 30.0));
        hRespReco->Fill(recoEt, w * pw);
        hRespTruth->Fill(pt, w * pw);
        hResp->Fill(recoEt, pt, w * pw);
        hInRange->Fill(pt, w);
      }
      if (reconstructed) hReco->Fill(pt, w);
      if (isolated) hIsoT->Fill(pt, w);
      if (identified) hIdT->Fill(pt, w);
    }
  }

  // ---------------- report ----------------
  std::cout << "\nCounts\n";
  for (auto& [k, v] : cnt) std::cout << Form("  %-12s %12lld\n", k.c_str(), v);
  std::cout << Form("\nTruth photons (weighted): all %.6g, vertex cut %.6g, selected %.6g, reconstructed %.6g, isolated %.6g, identified %.6g\n",
                    hTruth->Integral(), hTruthVtx->Integral(), hTruthSel->Integral(), hReco->Integral(), hIsoT->Integral(), hIdT->Integral());
  std::cout << Form("Signal A/B/C/D (weighted): %.6g / %.6g / %.6g / %.6g;  response entries %.6g\n", hSig[0]->Integral(), hSig[1]->Integral(),
                    hSig[2]->Integral(), hSig[3]->Integral(), hResp->Integral());
  if (noLayout) std::cout << "WARNING: " << noLayout << " events with photons before any file with a layout were skipped\n";
  if (badLength) std::cout << "WARNING: " << badLength << " events with arrays of unexpected length were skipped\n";
  fout.Write();
  fout.Close();
}
