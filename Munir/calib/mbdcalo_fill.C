// mbdcalo_fill.C — input of the MBD-calorimeter core band
//
// The unweighted 2D distribution of calo_total (y) against mbd_charge_sum (x), 150 x 150 bins on [0, 3000], before any
// MBD-calo cut, after the minimum-bias classifier, |z| < 10 cm, centrality in [0, 80), sample ownership (simulation) and
// the scaled bit 23 (data): one histogram for 0-80 % (the derivation input) and one per class.
// Photon or jet simulation (family phosim or jetsim): one list holds one kind.
//
// Usage: root -l -b -q 'calib/mbdcalo_fill.C("<list>","<out.root>",<isSim 0|1>)'

#include <TChain.h>
#include <TFile.h>
#include <TH2D.h>
#include <TTreeReader.h>
#include <TTreeReaderArray.h>
#include <TTreeReaderValue.h>

#include "../common/SimSamples.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <memory>
#include <string>
#include <vector>

void mbdcalo_fill(const char* listFile, const char* outFile, int isSim, long long maxEvents = -1)
{
  const int kTrigBit = 23;
  const double kVtxMax = 10.0;

  TChain chain("eventTree");
  std::vector<double> fileLow, fileHigh;
  std::vector<bool> fileJet;
  {
    std::ifstream in(listFile);
    std::string l;
    while (std::getline(in, l)) {
      if (l.empty() || l[0] == '#') continue;
      if (isSim) {
        const simsamp::Sample smp = simsamp::of(l);   // 2026-12-06: sample and range from sim_samples.h
        if (!smp.ok) { std::cout << "Skipping a file of an unknown sample: " << l << "\n"; continue; }
        fileLow.push_back(smp.lo); fileHigh.push_back(smp.hi); fileJet.push_back(smp.jet);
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
  const bool jets = isSim && !fileJet.empty() && fileJet[0];
  for (bool j : fileJet) if (j != jets) { std::cout << "ERROR: one list must hold either photon or jet files\n"; return; }
  std::unique_ptr<TTreeReaderArray<double>> stitchPt;
  if (isSim) stitchPt = std::make_unique<TTreeReaderArray<double>>(r, jets ? "truthjet04_pt" : "embdiag_stitch_photon_pt");
  TTreeReaderValue<int>    mbDec(r, "cent_mb_decision");
  TTreeReaderValue<double> vtxZ(r, "vtx_z");
  TTreeReaderValue<double> cent(r, "cent_value");
  TTreeReaderValue<double> mbdQ(r, "mbd_charge_sum");
  TTreeReaderValue<double> caloTotal(r, "calo_total");

  TFile fout(outFile, "RECREATE");
  TH2D* hAll = new TH2D("h_mbdcalo", "MBD charge vs total calo energy, 0-80%;MBD charge sum;total calorimeter energy [GeV]",
                        150, 0, 3000, 150, 0, 3000);
  const int cLo[3] = {0, 20, 50}, cHi[3] = {20, 50, 80};
  TH2D* hCls[3];
  for (int c = 0; c < 3; ++c)
    hCls[c] = new TH2D(Form("h_mbdcalo_c%d_%d", cLo[c], cHi[c]),
                       Form("MBD charge vs total calo energy, %d-%d%%;MBD charge sum;total calorimeter energy [GeV]", cLo[c], cHi[c]),
                       150, 0, 3000, 150, 0, 3000);

  long long n = 0, nSel = 0;
  while (r.Next()) {
    if (maxEvents > 0 && n >= maxEvents) break;
    ++n;
    if (isSim) {
      const int t = chain.GetTreeNumber();
      double sp = -1;   // the generator-filter photon, or the leading R = 0.4 truth jet
      if (jets) { for (size_t j = 0; j < stitchPt->GetSize(); ++j) sp = std::max(sp, (*stitchPt)[j]); }
      else if (stitchPt->GetSize()) sp = (*stitchPt)[0];
      if (!(sp >= fileLow[t] && sp < fileHigh[t])) continue;   // owned by another sample
    } else {
      if (rejectReason && **rejectReason == 1) continue;
      if (!((**trigScaled >> kTrigBit) & 1ULL)) continue;
    }
    if (*mbDec != 1) continue;
    if (!std::isfinite(*vtxZ) || std::fabs(*vtxZ) >= kVtxMax) continue;
    if (!std::isfinite(*cent) || *cent < 0 || *cent >= 80) continue;   // stored centrality [0,80), as the recipe
    if (!std::isfinite(*mbdQ) || !std::isfinite(*caloTotal)) continue;
    ++nSel;
    hAll->Fill(*mbdQ, *caloTotal);
    const double c = *cent - 0.5;   // analysis class convention
    for (int k = 0; k < 3; ++k)
      if (c >= cLo[k] && c < cHi[k]) hCls[k]->Fill(*mbdQ, *caloTotal);
  }
  std::cout << "Events read " << n << ", selected " << nSel << "\n";
  fout.Write();
  fout.Close();
  std::cout << "Wrote " << outFile << "\n";
}
