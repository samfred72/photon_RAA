// step7_fill.C — Step 7 (fill): efficiencies, signal leakage and unfolding response from the embedded photon simulation
//
// Events  : owned by the generator-filter photon (sample stitching, common/SimSamples.h), minimum-bias decision,
//           class (cent_value - 0.5), finite |z| <= 10 cm, MBD-calo band (family phosim)
// Weight  : sample weight x centrality weight of the 5 % slice (calib/cw_derive.C)
// Truth   : fiducial = |eta| < 0.7, truth isolation (R = 0.3) < 4 GeV, prompt class 1 or 2; the denominator
//           h_truth_pT_selected also counts events that fail only the MBD-calo band
// Photons : |eta| < 0.7, E_T >= 9 GeV, tower mask, common cuts, tight / non-tight from pho_id_class 3 / 1, isolated /
//           non-isolated from pho_iso_class 2 / 0; matched through pho_assoc_state == 2 -> pho_assoc_truthpho
// Stages  : h_truth_pT_selected, _reconstructed, _isolated, _identified (region A)
// Leakage : matched candidates with 0 < truth pT < 1000 and 15 < E_T < 34 -> h_<region>_cluster_signal_<c>
// Response: region-A matched candidates, reco = E_T + sigma_extra(pT) pT g (g one standard normal per stored photon,
//           TRandom3(42 x 1000003 + hash(part) + 1)), sigma_extra^2 = data^2 - mc^2 with sigma^2 = p0^2/pT + p1^2/pT^2 + p2^2,
//           data (0.15, 0.05, 0.05), mc (0.185, 0, 0.04); 15 < reco < 34
//           -> h_response_full_<c>, h_pT_reco_response_<c>, h_pT_truth_response_<c>, h_truth_pT_in_range_<c>
// With variants = 1 every histogram again in wp_<name>/ for the working points of common/WpVariants.h.
//
// Usage: root -l -b -q 'sim/step7_fill.C("<list>","<out.root>","<mask>","<band yaml>","<cw txt>",1,-1,1)'

#include <TChain.h>
#include <TDirectory.h>
#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TTreeReader.h>
#include <TTreeReaderArray.h>
#include <TTreeReaderValue.h>

#include "../common/CentClasses.h"

#include "../common/SimSamples.h"

#include <cmath>
#include <fstream>
#include <iostream>
#include <memory>
#include <set>
#include <sstream>
#include <string>
#include <utility>
#include <filesystem>
#include <TRandom3.h>
#include <TString.h>
#include <vector>

#include "../common/WpVariants.h"
#include "../common/MbdCaloBand.h"
#include "../common/TowerMask.h"
#include "../common/Binning.h"

namespace step7 {
inline bool inRange(double v, double lo, double hi) { return v > lo && v < hi; }   // PPG12 InRange: strictly inside
// PJ::SigmaExtraFrac of PPG12, with its values
inline double sigmaExtraFrac(double pt)
{
  if (pt <= 0) return 0.0;
  const double d0 = 0.15, d1 = 0.05, d2 = 0.05, m0 = 0.185, m1 = 0.0, m2 = 0.04;
  const double sd2 = (d0 * d0) / pt + (d1 * d1) / (pt * pt) + d2 * d2;
  const double sm2 = (m0 * m0) / pt + (m1 * m1) / (pt * pt) + m2 * m2;
  return (sd2 > sm2) ? std::sqrt(sd2 - sm2) : 0.0;
}
}  // namespace step7

void step7_fill(const char* listFile, const char* outFile, const char* maskFile = "",
               const char* bandFile = "", const char* cwFile = "", int smear = 1, long long maxEvents = -1,
               int variants = 0)
{
  const int kModelView = 1;   // H0
  const double kVtxMax = 10.0, kEtaMax = 0.7, kMinEt = 9.0, kTruthIsoMax = 4.0;
  const std::vector<double> reco = bins::reco(), truth = bins::truth();   // common/Binning.h
  // classes of cent_classes.h (2026-12-06): 0-20, 20-50, 50-80 % as before, plus 0-10, 10-30, 30-50 % (Sam's scheme)
  constexpr int nCent = centcls::kN;
  const double* cLo = centcls::kLo;
  const double* cHi = centcls::kHi;

  // ---------------- inputs: mask, band, centrality weights ----------------
  const towermask::Mask mask = towermask::read(maskFile);
  if (mask.empty()) { std::cout << "ERROR: empty tower mask " << maskFile << "\n"; return; }
  mbdband::Band band = mbdband::frozenPhosim();
  if (bandFile && bandFile[0] && !mbdband::readBand(bandFile, "phosim", band)) { std::cout << "ERROR: no phosim band in " << bandFile << "\n"; return; }
  std::vector<double> cw = {3.25079, 2.38966, 1.8916, 1.51364, 1.30394, 1.03564, 0.756647, 0.603402,
                            0.466559, 0.347396, 0.238313, 0.195195, 0.10888, 0.0883179, 0.0509975, 0.0381916};
  if (cwFile && cwFile[0]) {
    std::ifstream in(cwFile);
    std::string l;
    std::vector<double> w;
    while (std::getline(in, l)) {
      if (l.empty() || l[0] == '#') continue;
      std::istringstream ss(l);
      double lo, hi, x;
      if (ss >> lo >> hi >> x) w.push_back(x);
    }
    if (w.size() != 16) { std::cout << "ERROR: " << cwFile << " does not hold 16 weights\n"; return; }
    cw = w;
  }
  std::cout << "Tower mask: " << mask.size() << " towers from " << maskFile << "\n"
            << "MBD-calo band: " << (bandFile && bandFile[0] ? bandFile : "frozen mbd_calo_cubic_20261020") << " (phosim)\n"
            << "Centrality weights: " << (cwFile && cwFile[0] ? cwFile : "the PPG12 working point") << ", 0-5 %: " << cw[0] << "\n";

  // ---------------- input files and samples ----------------
  TChain chain("eventTree");
  std::vector<double> fileWeight, fileLow, fileHigh;
  std::vector<std::string> fileNames;
  {
    std::ifstream in(listFile);
    std::string l;
    while (std::getline(in, l)) {
      if (l.empty() || l[0] == '#') continue;
      const simsamp::Sample smp = simsamp::of(l);   // 2026-12-06: sample, weight and range from sim_samples.h
      if (!smp.ok || smp.jet) { std::cout << "Skipping a file of an unknown or jet sample: " << l << "\n"; continue; }
      fileWeight.push_back(smp.w); fileLow.push_back(smp.lo); fileHigh.push_back(smp.hi);
      chain.Add(l.c_str());
      fileNames.push_back(l);
    }
  }
  int coneAt = -1;
  if (variants) {
    coneAt = wpv::coneIndex(fileNames);
    if (coneAt < 0) { std::cout << "ERROR: no R = 0.3 cone index for the variants, stopping\n"; return; }
  }
  std::cout << "SIMULATION: " << chain.GetNtrees() << " files, " << chain.GetEntries() << " entries\n";

  TTreeReader r(&chain);
  TTreeReaderArray<double> stitchPt(r, "embdiag_stitch_photon_pt");
  TTreeReaderValue<int>    mbDec(r, "cent_mb_decision");
  TTreeReaderValue<double> vtxZ(r, "vtx_z");
  TTreeReaderValue<double> cent(r, "cent_value");
  TTreeReaderValue<double> mbdQ(r, "mbd_charge_sum");
  TTreeReaderValue<double> caloTotal(r, "calo_total");
  TTreeReaderArray<double> et(r, "pho_et");
  TTreeReaderArray<double> eta(r, "pho_eta");
  TTreeReaderArray<double> npb(r, "pho_npb_score");
  TTreeReaderArray<int>    idClass(r, "pho_id_class");
  TTreeReaderArray<int>    isoClass(r, "pho_iso_class");
  TTreeReaderArray<int>    assocState(r, "pho_assoc_state");
  TTreeReaderArray<int>    assocTruth(r, "pho_assoc_truthpho");
  TTreeReaderArray<double> sEt1(r, "shv_et1"), sE11e33(r, "shv_e11_over_e33"), sE32e35(r, "shv_e32_over_e35");
  TTreeReaderArray<int>    sCEta(r, "shv_center_eta_index"), sCPhi(r, "shv_center_phi_index");
  TTreeReaderArray<double> tPt(r, "truthpho_pt"), tEta(r, "truthpho_eta"), tIso(r, "truthpho_truth_isolation_r03");
  TTreeReaderArray<int>    tPrompt(r, "truthpho_prompt_class");
  std::unique_ptr<TTreeReaderArray<double>> bdt, cone;
  if (variants) {
    bdt = std::make_unique<TTreeReaderArray<double>>(r, "pho_bdt_score");
    cone = std::make_unique<TTreeReaderArray<double>>(r, "isow_cone_sum");
  }

  // ---------------- histograms (the PPG12 names); set 0 = nominal at the top level, 1.. = variants in wp_<name> ----------------
  TFile fout(outFile, "RECREATE");
  const char* regions[4] = {"tight_iso", "tight_noniso", "nontight_iso", "nontight_noniso"};
  struct Set {
    TH1D *sel[centcls::kN], *rec[centcls::kN], *iso[centcls::kN], *id[centcls::kN];
    TH1D *reg[4][centcls::kN], *sig[4][centcls::kN], *bkg[4][centcls::kN];
    TH2D* resp[centcls::kN];
    TH1D *respReco[centcls::kN], *respTruth[centcls::kN], *inRange[centcls::kN];
  };
  const auto& wps = wpv::variants();
  const int nSet = 1 + (variants ? (int)wps.size() : 0);
  std::vector<Set> S(nSet);
  for (int s = 0; s < nSet; ++s) {
    if (s > 0) fout.mkdir(Form("wp_%s", wps[s - 1].name))->cd();
    Set& Z = S[s];
    for (int c = 0; c < nCent; ++c) {
      auto bookT = [&](const char* base) {
        TH1D* h = new TH1D(Form("%s_%d", base, c), Form("%g-%g %%;Truth photon p_{T} [GeV];Weighted photons", cLo[c], cHi[c]),
                           (int)truth.size() - 1, truth.data());
        h->Sumw2();
        return h;
      };
      Z.sel[c] = bookT("h_truth_pT_selected");
      Z.rec[c] = bookT("h_truth_pT_reconstructed");
      Z.iso[c] = bookT("h_truth_pT_isolated");
      Z.id[c] = bookT("h_truth_pT_identified");
      for (int k = 0; k < 4; ++k) {
        auto bookR = [&](const std::string& base) {
          TH1D* h = new TH1D(Form("%s_%d", base.c_str(), c), Form("%g-%g %%;Photon E_{T} [GeV];Weighted photons", cLo[c], cHi[c]),
                             (int)reco.size() - 1, reco.data());
          h->Sumw2();
          return h;
        };
        Z.reg[k][c] = bookR(std::string("h_") + regions[k] + "_cluster");
        Z.sig[k][c] = bookR(std::string("h_") + regions[k] + "_cluster_signal");
        Z.bkg[k][c] = bookR(std::string("h_") + regions[k] + "_cluster_background");
      }
      // response (step 7)
      Z.resp[c] = new TH2D(Form("h_response_full_%d", c), Form("%g-%g %%;reco E_{T} [GeV];truth p_{T} [GeV]", cLo[c], cHi[c]), (int)reco.size() - 1,
                           reco.data(), (int)truth.size() - 1, truth.data());
      Z.resp[c]->Sumw2();
      Z.respReco[c] = new TH1D(Form("h_pT_reco_response_%d", c), Form("%g-%g %%;reco E_{T} [GeV];weighted", cLo[c], cHi[c]), (int)reco.size() - 1, reco.data());
      Z.respTruth[c] = new TH1D(Form("h_pT_truth_response_%d", c), Form("%g-%g %%;truth p_{T} [GeV];weighted", cLo[c], cHi[c]), (int)truth.size() - 1, truth.data());
      Z.inRange[c] = new TH1D(Form("h_truth_pT_in_range_%d", c), Form("%g-%g %%;truth p_{T} [GeV];weighted", cLo[c], cHi[c]), (int)truth.size() - 1, truth.data());
      Z.respReco[c]->Sumw2();
      Z.respTruth[c]->Sumw2();
      Z.inRange[c]->Sumw2();
    }
    fout.cd();
  }

  // a candidate: region and isolation per set (set 0 = the trees' classes, as before)
  struct Cand { double et; int truth; double draw; std::vector<int> region; std::vector<char> iso; };
  std::cout << "Response smearing: " << (smear ? "on (PPG12 nominal)" : "off (PPG12 _nosmear)") << "\n";
  if (nSet > 1) std::cout << "Working-point variants: " << nSet - 1 << " (wp_variants.h)\n";
  const unsigned int kSeed = 42;   // the PPG12 config random_seed
  int lastTree = -1;
  std::unique_ptr<TRandom3> rng;
  std::vector<double> draws;
  long long n = 0, nSel = 0, nBandFail = 0, nNoCone = 0;
  while (r.Next()) {
    if (maxEvents > 0 && n >= maxEvents) break;
    ++n;
    // PPG12 InitRandom: a new generator per part, one standard normal per stored photon, before any cut
    if (smear) {
      if (chain.GetTreeNumber() != lastTree) {
        lastTree = chain.GetTreeNumber();
        const std::string canonical = std::filesystem::canonical(chain.GetCurrentFile()->GetName()).string();
        const UInt_t id = TString(canonical.c_str()).Hash();
        rng = std::make_unique<TRandom3>(kSeed * 1000003u + id + 1u);
        if (lastTree < 3) std::cout << "  part " << canonical << ": hash " << id << "\n";
      }
      draws.assign(et.GetSize(), 0.);
      for (size_t i = 0; i < et.GetSize(); ++i) draws[i] = rng->Gaus(0., 1.);
    }
    // sample ownership
    const int tf = chain.GetTreeNumber();
    if (stitchPt.GetSize() == 0) continue;
    if (!(stitchPt[0] >= fileLow[tf] && stitchPt[0] < fileHigh[tf])) continue;
    // centrality: none without the minimum-bias decision
    if (*mbDec != 1) continue;
    const double c = *cent - 0.5;
    const std::vector<int> ics = centcls::classesOf(c);   // one class of each scheme (cent_classes.h)
    if (ics.empty()) continue;
    const int slice = (int)std::floor(c / 5.);
    if (slice < 0 || slice > 15) continue;
    const double w = fileWeight[tf] * cw[slice];
    // vertex
    if (!std::isfinite(*vtxZ) || std::fabs(*vtxZ) > kVtxMax) continue;

    auto fiducial = [&](size_t t) {
      return std::fabs(tEta[t]) < kEtaMax && tIso[t] < kTruthIsoMax && (tPrompt[t] == 1 || tPrompt[t] == 2);
    };
    // MBD-calo band: an event outside stays in the denominator only
    if (!mbdband::pass(band, *mbdQ, *caloTotal)) {
      ++nBandFail;
      for (size_t t = 0; t < tPt.GetSize(); ++t)
        if (fiducial(t))
          for (int s = 0; s < nSet; ++s) for (int ic : ics) S[s].sel[ic]->Fill(tPt[t], w);
      continue;
    }
    ++nSel;

    // candidates
    std::vector<Cand> cands;
    const size_t np = et.GetSize();
    const size_t nViews = np ? sEt1.GetSize() / np : 0;
    const size_t nRadii = (np && cone) ? cone->GetSize() / np : 0;
    for (size_t i = 0; i < np; ++i) {
      if (!(et[i] >= kMinEt) || !(std::fabs(eta[i]) < kEtaMax)) continue;
      const size_t v = nViews * i + kModelView;
      if (mask.count({sCEta[v], sCPhi[v]})) continue;
      Cand k{et[i], (assocState[i] == 2) ? assocTruth[i] : -1, smear ? draws[i] : 0., std::vector<int>(nSet, -1), std::vector<char>(nSet, 0)};
      const bool common = npb[i] > 0.5 && sEt1[v] > 0.6 && sEt1[v] < 1.0 && sE11e33[v] > -1.0 && sE11e33[v] < 0.98 &&
                          sE32e35[v] > 0.8 && sE32e35[v] < 1.0;
      // set 0: the trees' classes
      k.iso[0] = isoClass[i] == 2;   // isolation does not need the common cuts (PPG12 Classify sets iso_pass first)
      if (common) {
        const bool tight = idClass[i] == 3, nontight = idClass[i] == 1;
        const bool iso = isoClass[i] == 2, noniso = isoClass[i] == 0;
        if (tight && iso) k.region[0] = 0;
        else if (tight && noniso) k.region[0] = 1;
        else if (nontight && iso) k.region[0] = 2;
        else if (nontight && noniso) k.region[0] = 3;
      }
      // variants: BDT score and R = 0.3 cone sum with the lines of wp_variants.h (c = cent_value)
      if (nSet > 1) {
        const double cs = (nRadii * np == cone->GetSize() && (size_t)coneAt < nRadii) ? (*cone)[nRadii * i + coneAt] : NAN;
        if (!std::isfinite(cs)) ++nNoCone;
        for (int s = 1; s < nSet; ++s) {
          k.iso[s] = wpv::isoOf(wps[s - 1], cs, *cent) == 1;
          if (common) k.region[s] = wpv::regionOf(wps[s - 1], (*bdt)[i], cs, *cent);
        }
      }
      cands.push_back(k);
    }

    // truth loop: efficiencies and signal, per set
    std::vector<std::vector<char>> isSignal(nSet, std::vector<char>(cands.size(), 0));
    for (size_t t = 0; t < tPt.GetSize(); ++t) {
      if (!fiducial(t)) continue;
      const double pt = tPt[t];
      for (int s = 0; s < nSet; ++s) {
        Set& Z = S[s];
        for (int ic : ics) Z.sel[ic]->Fill(pt, w);
        bool rec = false, isol = false, ident = false;
        for (size_t j = 0; j < cands.size(); ++j) {
          if (cands[j].truth != (int)t) continue;
          rec = true;
          isol |= (bool)cands[j].iso[s];
          ident |= cands[j].region[s] == 0;
          if (step7::inRange(pt, truth.front(), truth.back()) && step7::inRange(cands[j].et, reco.front(), reco.back())) {
            isSignal[s][j] = 1;
            if (cands[j].region[s] >= 0) for (int ic : ics) Z.sig[cands[j].region[s]][ic]->Fill(cands[j].et, w);
          }
          const double recoEt = cands[j].et + (smear ? step7::sigmaExtraFrac(pt) * pt * cands[j].draw : 0.);   // PPG12 MakeResponse
          if (cands[j].region[s] == 0 && step7::inRange(pt, truth.front(), truth.back()) && step7::inRange(recoEt, reco.front(), reco.back())) {   // response (step 7)
            for (int ic : ics) Z.resp[ic]->Fill(recoEt, pt, w);
            for (int ic : ics) Z.respReco[ic]->Fill(recoEt, w);
            for (int ic : ics) Z.respTruth[ic]->Fill(pt, w);
            for (int ic : ics) Z.inRange[ic]->Fill(pt, w);
          }
        }
        if (rec) for (int ic : ics) Z.rec[ic]->Fill(pt, w);
        if (isol) for (int ic : ics) Z.iso[ic]->Fill(pt, w);
        if (ident) for (int ic : ics) Z.id[ic]->Fill(pt, w);
      }
    }
    // all candidates per region, and the non-signal ones
    for (int s = 0; s < nSet; ++s)
      for (size_t j = 0; j < cands.size(); ++j) {
        if (cands[j].region[s] < 0) continue;
        for (int ic : ics) S[s].reg[cands[j].region[s]][ic]->Fill(cands[j].et, w);
        if (!isSignal[s][j]) for (int ic : ics) S[s].bkg[cands[j].region[s]][ic]->Fill(cands[j].et, w);
      }
  }

  for (int c = 0; c < nCent; ++c)
    std::cout << Form("  response %g-%g %%: entries %.0f, weighted %.4g\n", cLo[c], cHi[c], S[0].resp[c]->GetEntries(), S[0].resp[c]->Integral());
  std::cout << "Events read " << n << ", selected " << nSel << ", outside the MBD-calo band " << nBandFail << "\n";
  for (int c = 0; c < nCent; ++c)
    std::cout << Form("  %g-%g %%: truth selected %.4g, identified %.4g (entries %.0f / %.0f)\n", cLo[c], cHi[c],
                      S[0].sel[c]->Integral(), S[0].id[c]->Integral(), S[0].sel[c]->GetEntries(), S[0].id[c]->GetEntries());
  for (int s = 1; s < nSet; ++s) {
    std::cout << "  variant " << wps[s - 1].name << ": identified / selected";
    for (int c = 0; c < nCent; ++c)
      std::cout << Form("   %g-%g %%: %.4f", cLo[c], cHi[c], S[s].sel[c]->Integral() > 0 ? S[s].id[c]->Integral() / S[s].sel[c]->Integral() : 0.);
    std::cout << "\n";
  }
  if (nSet > 1) std::cout << "Variants: " << nNoCone << " candidates without a cone sum\n";
  fout.Write();
  fout.Close();
  std::cout << "Wrote " << outFile << "\n";
}
