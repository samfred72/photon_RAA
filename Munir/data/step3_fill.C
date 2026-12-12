// step3_fill.C — Step 3: normalisation inputs of one Au+Au run
//
// exposure : per part file, the live count of the minimum-bias bit 14 (gl1_live[14]) from its first to its last row,
//            divided by the run's bit-23 prescale (meta/trigger_run_info "prescale"[23]); rows rejected before
//            reconstruction or with a zero live counter are not readings.                       -> h_exposure_run
// vertex   : bit-23 events with the minimum-bias decision, a class in 0-80 %, inside the MBD-calo band and a finite
//            vertex, before the vertex cut                                                       -> h_vertexz_centrality
//            (vertex fraction = |z| <= 10 cm over |z| < 60 cm per class, in data/scheme_inputs.C)
// check    : h_events, events per class with |z| <= 10 cm (equals step 1's h_events)
//
// Usage: root -l -b -q 'data/step3_fill.C("<run list>","<out.root>","<band yaml>")'

#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TObjString.h>
#include <TTree.h>
#include <TTreeReader.h>
#include <TTreeReaderArray.h>
#include <TTreeReaderValue.h>

#include <algorithm>
#include <cmath>
#include <cstring>
#include <fstream>
#include <iostream>
#include <memory>
#include <sstream>
#include <string>
#include <vector>
#include "../common/MbdCaloBand.h"
#include "../common/MetaJson.h"


void step3_fill(const char* listFile, const char* outFile, const char* bandFile = "", long long maxEvents = -1)
{
  const int kTrigBit = 23, kMbBit = 14;
  const double kVtxMax = 10.0, kCentShift = 0.5;
  const int nCent = 3;
  const double cLo[nCent] = {0, 20, 50}, cHi[nCent] = {20, 50, 80};

  mbdband::Band band = mbdband::frozenData();
  if (bandFile && bandFile[0]) {
    if (!mbdband::readBand(bandFile, "data", band)) { std::cout << "ERROR: no data band in " << bandFile << "\n"; return; }
    std::cout << "MBD-calo band: " << bandFile << " (data)\n";
  } else {
    std::cout << "MBD-calo band: frozen mbd_calo_cubic_20261020 (data)\n";
  }

  TFile fout(outFile, "RECREATE");
  TH1D* hExp = new TH1D("h_exposure_run", "Photon-trigger exposure;Run;Minimum-bias events", 80000 - 66000 + 1, 66000 - 0.5, 80000 + 0.5);
  TH2D* hVz = new TH2D("h_vertexz_centrality", "Events before the vertex cut;Vertex Z [cm];Centrality [%]", 240, -120, 120, 100, 0, 100);
  TH1D* hEvt = new TH1D("h_events", "selected events per class (|z| <= 10 cm);class;events", nCent, 0, nCent);
  TH1D* hPrescale = new TH1D("h_prescale_run", "bit-23 prescale of the last part;Run;prescale", 80000 - 66000 + 1, 66000 - 0.5, 80000 + 0.5);
  hExp->Sumw2();

  std::ifstream in(listFile);
  std::string path;
  int nParts = 0, nPartsExp = 0;
  long long nRows = 0;
  TH1D* hZero = new TH1D("h_zero_live_reason", "rows with gl1_live[14] == 0;evt_reject_reason;rows", 12, -2.5, 9.5);
  while (std::getline(in, path)) {
    if (path.empty() || path[0] == '#') continue;
    std::unique_ptr<TFile> f(TFile::Open(path.c_str()));
    if (!f || f->IsZombie()) { std::cout << "WARNING: cannot open " << path << "\n"; continue; }
    ++nParts;
    double prescale = NAN;
    if (auto* s = dynamic_cast<TObjString*>(f->Get("meta/trigger_run_info")))
      prescale = metajson::arrayElement(s->GetString().Data(), "prescale", kTrigBit);
    if (nParts == 1) std::cout << "first part: bit-23 prescale " << prescale << "\n";

    TTree* t = dynamic_cast<TTree*>(f->Get("eventTree"));
    if (!t) { std::cout << "WARNING: no eventTree in " << path << "\n"; continue; }
    const bool hasReject = t->GetBranch("evt_reject_reason") != nullptr;
    TTreeReader r(t);
    std::unique_ptr<TTreeReaderValue<int>> reject;
    if (hasReject) reject = std::make_unique<TTreeReaderValue<int>>(r, "evt_reject_reason");
    TTreeReaderValue<int> run(r, "evt_run");
    TTreeReaderArray<unsigned long long> live(r, "gl1_live");
    TTreeReaderValue<unsigned long long> trigScaled(r, "trig_scaled");
    TTreeReaderValue<int> mbDec(r, "cent_mb_decision");
    TTreeReaderValue<double> vtxZ(r, "vtx_z");
    TTreeReaderValue<double> cent(r, "cent_value");
    TTreeReaderValue<double> mbdQ(r, "mbd_charge_sum");
    TTreeReaderValue<double> caloTotal(r, "calo_total");

    unsigned long long low = ~0ULL, high = 0;
    int partRun = -1;
    while (r.Next()) {
      if (maxEvents > 0 && nRows >= maxEvents) break;
      ++nRows;
      const bool zeroLive = live.GetSize() <= (size_t)kMbBit || live[kMbBit] == 0;
      if (zeroLive) hZero->Fill(reject ? **reject : -1);
      if (reject && **reject == 1) continue;   // rejected rows: zero counters, no event
      if (partRun < 0) partRun = *run;
      if (!zeroLive) {                         // a zero counter is no reading (version 2)
        low = std::min(low, live[kMbBit]);
        high = std::max(high, live[kMbBit]);
      }
      if (!((*trigScaled >> kTrigBit) & 1ULL)) continue;
      if (*mbDec != 1) continue;
      const double c = *cent - kCentShift;
      int ic = -1;
      for (int k = 0; k < nCent; ++k) if (std::isfinite(c) && c >= cLo[k] && c < cHi[k]) ic = k;
      if (ic < 0) continue;
      if (!mbdband::pass(band, *mbdQ, *caloTotal)) continue;
      if (!std::isfinite(*vtxZ)) continue;
      hVz->Fill(*vtxZ, c);
      if (std::fabs(*vtxZ) <= kVtxMax) hEvt->Fill(ic);
    }
    if (partRun > 0 && prescale > 0 && high >= low) {
      hExp->Fill(partRun, (high - low) / prescale);
      hPrescale->SetBinContent(hPrescale->FindBin(partRun), prescale);
      ++nPartsExp;
    }
    if (maxEvents > 0 && nRows >= maxEvents) break;
  }
  fout.cd();
  std::cout << "Parts " << nParts << " (with exposure " << nPartsExp << "), rows " << nRows << "\n"
            << Form("Exposure %.6g minimum-bias events\n", hExp->Integral());
  std::cout << "Rows with a zero live counter, per reject code:";
  for (int b = 1; b <= hZero->GetNbinsX(); ++b)
    if (hZero->GetBinContent(b) > 0) std::cout << Form("  %d: %.0f", (int)hZero->GetBinCenter(b), hZero->GetBinContent(b));
  std::cout << "\n";
  for (int k = 0; k < nCent; ++k) std::cout << Form("  %g-%g %%: events with |z| <= 10 cm %.0f\n", cLo[k], cHi[k], hEvt->GetBinContent(k + 1));
  fout.Write();
  fout.Close();
  std::cout << "Wrote " << outFile << "\n";
}
