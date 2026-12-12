// cw_fill.C — input of the centrality weights of the embedded simulation
//
// Per event, the centrality (cent_value - 0.5) of the event's leading tight isolated candidate (region A) with
// 15 <= E_T < 35 GeV -> h_centrality_tight_iso (100 bins of 1 %), and of every selected event -> h_centrality.
// Data: weight 1, not rejected, scaled bit 23. Simulation: sample weight (common/SimSamples.h), events owned by the
// generator-filter photon (photon samples) or the leading R = 0.4 truth jet (jet samples; one list holds one kind).
// Both: minimum-bias decision, |z| <= 10 cm, 0-80 %, MBD-calo band (data, phosim or jetsim).
// Photons: |eta| < 0.7, E_T >= 9 GeV, tower mask, common cuts, pho_id_class 3, pho_iso_class 2.
//
// Usage: root -l -b -q 'calib/cw_fill.C("<list>","<out.root>",<isSim 0|1>,"<mask>","<band yaml>")'

#include <TChain.h>
#include <TFile.h>
#include <TH1D.h>
#include <TTreeReader.h>
#include <TTreeReaderArray.h>
#include <TTreeReaderValue.h>

#include "../common/SimSamples.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <memory>
#include <set>
#include <sstream>
#include <string>
#include <utility>
#include <vector>
#include "../common/MbdCaloBand.h"
#include "../common/TowerMask.h"


void cw_fill(const char* listFile, const char* outFile, int isSim,
             const char* maskFile = "", const char* bandFile = "", long long maxEvents = -1)
{
  const int kTrigBit = 23, kModelView = 1;   // H0
  const double kVtxMax = 10.0, kEtaMax = 0.7, kMinEt = 9.0;

  // ---------------- tower mask and band ----------------
  const towermask::Mask mask = towermask::read(maskFile);
  if (mask.empty()) { std::cout << "ERROR: empty tower mask " << maskFile << "\n"; return; }
  bool jets = false;   // a list of jet files?
  {
    std::ifstream in(listFile);
    std::string l;
    while (std::getline(in, l)) if (!l.empty() && l[0] != '#') { jets = isSim && simsamp::isJetPath(l); break; }
  }
  mbdband::Band band = mbdband::frozen(isSim, jets);
  const std::string family = isSim ? (jets ? "jetsim" : "phosim") : "data";
  if (bandFile && bandFile[0]) {
    if (!mbdband::readBand(bandFile, family, band)) { std::cout << "ERROR: no " << family << " band in " << bandFile << "\n"; return; }
  }
  std::cout << "Tower mask: " << mask.size() << " towers from " << maskFile << "\n"
            << "MBD-calo band: " << (bandFile && bandFile[0] ? bandFile : "frozen mbd_calo_cubic_20261020") << " (" << family << ")\n";

  // ---------------- input ----------------
  TChain chain("eventTree");
  std::vector<double> fileWeight, fileLow, fileHigh;
  {
    std::ifstream in(listFile);
    std::string l;
    while (std::getline(in, l)) {
      if (l.empty() || l[0] == '#') continue;
      if (isSim) {
        const bool isJetFile = simsamp::isJetPath(l);
        if (isJetFile != jets) { std::cout << "ERROR: one list must hold either photon or jet files\n"; return; }
        const simsamp::Sample smp = simsamp::of(l);   // 2026-12-06: sample, weight and range from sim_samples.h
        if (!smp.ok) { std::cout << "Skipping a file of an unknown sample: " << l << "\n"; continue; }
        fileWeight.push_back(smp.w); fileLow.push_back(smp.lo); fileHigh.push_back(smp.hi);
      }
      chain.Add(l.c_str());
    }
  }
  std::cout << (isSim ? "SIMULATION" : "DATA") << ": " << chain.GetNtrees() << " files, " << chain.GetEntries() << " entries\n";

  chain.LoadTree(0);
  const bool hasReject = chain.GetBranch("evt_reject_reason") != nullptr;
  TTreeReader r(&chain);
  std::unique_ptr<TTreeReaderValue<int>> rejectReason;
  if (hasReject) rejectReason = std::make_unique<TTreeReaderValue<int>>(r, "evt_reject_reason");
  std::unique_ptr<TTreeReaderValue<unsigned long long>> trigScaled;
  if (!isSim) trigScaled = std::make_unique<TTreeReaderValue<unsigned long long>>(r, "trig_scaled");
  std::unique_ptr<TTreeReaderArray<double>> stitchPt;
  if (isSim) stitchPt = std::make_unique<TTreeReaderArray<double>>(r, jets ? "truthjet04_pt" : "embdiag_stitch_photon_pt");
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
  TTreeReaderArray<double> sEt1(r, "shv_et1"), sE11e33(r, "shv_e11_over_e33"), sE32e35(r, "shv_e32_over_e35");
  TTreeReaderArray<int>    sCEta(r, "shv_center_eta_index"), sCPhi(r, "shv_center_phi_index");

  TFile fout(outFile, "RECREATE");
  TH1D* hCent = new TH1D("h_centrality_tight_iso", "Leading tight isolated candidate, 15-35 GeV;Centrality [%];Weighted events", 100, 0, 100);
  hCent->Sumw2();
  TH1D* hCentEvt = new TH1D("h_centrality", "Selected events;Centrality [%];Weighted events", 100, 0, 100);
  hCentEvt->Sumw2();

  long long n = 0, nSel = 0, nLead = 0;
  while (r.Next()) {
    if (maxEvents > 0 && n >= maxEvents) break;
    ++n;
    double w = 1.;
    if (isSim) {
      const int t = chain.GetTreeNumber();
      double sp = -1;   // the generator-filter photon, or the leading R = 0.4 truth jet
      if (jets) { for (size_t j = 0; j < stitchPt->GetSize(); ++j) sp = std::max(sp, (*stitchPt)[j]); }
      else if (stitchPt->GetSize()) sp = (*stitchPt)[0];
      if (!(sp >= fileLow[t] && sp < fileHigh[t])) continue;
      w = fileWeight[t];
    } else {
      if (rejectReason && **rejectReason == 1) continue;
      if (!((**trigScaled >> kTrigBit) & 1ULL)) continue;
    }
    if (*mbDec != 1) continue;
    if (!std::isfinite(*vtxZ) || std::fabs(*vtxZ) > kVtxMax) continue;
    const double c = *cent - 0.5;
    if (!(c >= 0 && c < 80)) continue;
    if (!mbdband::pass(band, *mbdQ, *caloTotal)) continue;
    ++nSel;
    hCentEvt->Fill(c, w);

    const size_t np = et.GetSize();
    if (np == 0) continue;
    const size_t nViews = sEt1.GetSize() / np;
    if (nViews * np != sEt1.GetSize() || (size_t)kModelView >= nViews) continue;
    double leadEt = -1;
    for (size_t i = 0; i < np; ++i) {
      if (!(std::fabs(eta[i]) < kEtaMax) || !(et[i] >= kMinEt)) continue;
      const size_t v = nViews * i + kModelView;
      if (mask.count({sCEta[v], sCPhi[v]})) continue;
      if (!(npb[i] > 0.5 && sEt1[v] > 0.6 && sEt1[v] < 1.0 && sE11e33[v] < 0.98 && sE32e35[v] > 0.8 && sE32e35[v] < 1.0)) continue;
      if (idClass[i] != 3 || isoClass[i] != 2) continue;   // region A
      if (!(et[i] >= 15 && et[i] < 35)) continue;
      if (et[i] >= leadEt) leadEt = et[i];
    }
    if (leadEt > 0) { hCent->Fill(c, w); ++nLead; }
  }
  std::cout << "Events read " << n << ", selected " << nSel << ", with a leading tight isolated candidate " << nLead << "\n";
  fout.Write();
  fout.Close();
  std::cout << "Wrote " << outFile << "\n";
}
