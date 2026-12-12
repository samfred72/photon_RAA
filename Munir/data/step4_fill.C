// step4_fill.C — Step 4: photon-trigger efficiency inputs of one Au+Au run
//
// reference events : scaled bit 12 (MBD N&S >= 2, |z| < 10 cm) or bit 14 (|z| < 150 cm), with the spectrum's event
//                    selection without the trigger (not rejected, minimum-bias decision, |z| <= 10 cm, class 0-80 %,
//                    MBD-calo band)
// candidate levels : "accepted" (|eta| < 0.7, tower mask), "tight" (+ common cuts, pho_id_class 3),
//                    "tight_iso" (+ pho_iso_class 2); no E_T cut (axis 5-50 GeV in 1 GeV bins)
// histograms       : h_trig_all_ref<bit>_<level> (E_T x centrality) and h_trig_fired_ref<bit>_<level> (live bit 23 set)
// per run          : h_run_info, GL1 live and scaled counts of bits 12, 14, 23, the exposure and event counts
// The efficiency (data/step4_summary.C, data/scheme_inputs.C) weights each run by exposure / scaled count of the
// reference bit.
//
// Usage: root -l -b -q 'data/step4_fill.C("<run list>","<out.root>","<mask>","<band yaml>")'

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
#include <set>
#include <sstream>
#include <string>
#include <utility>
#include <vector>
#include "../common/MbdCaloBand.h"
#include "../common/MetaJson.h"
#include "../common/TowerMask.h"

namespace step4 {
// running min/max of one GL1 counter in one part; zero = no reading
struct Span {
  unsigned long long low = ~0ULL, high = 0;
  void add(unsigned long long v) { if (v > 0) { low = std::min(low, v); high = std::max(high, v); } }
  double value() const { return high >= low ? (double)(high - low) : 0.; }
};
}  // namespace step4

void step4_fill(const char* listFile, const char* outFile, const char* maskFile = "",
                const char* bandFile = "", long long maxEvents = -1)
{
  const int kTrigBit = 23, kMbBit = 14, kModelView = 1;   // H0 view, as steps 1 and 5
  const int nRef = 2, refBit[nRef] = {12, 14};
  const int nLev = 3;
  const char* levName[nLev] = {"accepted", "tight", "tight_iso"};
  const double kVtxMax = 10.0, kEtaMax = 0.7, kCentShift = 0.5;
  const double cLo[3] = {0, 20, 50}, cHi[3] = {20, 50, 80};

  const towermask::Mask mask = towermask::read(maskFile);
  std::cout << "Tower mask: " << mask.size() << " towers from " << maskFile << "\n";
  if (mask.empty()) { std::cout << "ERROR: empty tower mask, stopping\n"; return; }
  mbdband::Band band = mbdband::frozenData();
  if (bandFile && bandFile[0]) {
    if (!mbdband::readBand(bandFile, "data", band)) { std::cout << "ERROR: no data band in " << bandFile << "\n"; return; }
    std::cout << "MBD-calo band: " << bandFile << " (data)\n";
  } else {
    std::cout << "MBD-calo band: frozen mbd_calo_cubic_20261020 (data)\n";
  }

  TFile fout(outFile, "RECREATE");
  TH2D* hAll[nRef][nLev];
  TH2D* hFired[nRef][nLev];
  for (int r = 0; r < nRef; ++r)
    for (int l = 0; l < nLev; ++l) {
      hAll[r][l] = new TH2D(Form("h_trig_all_ref%d_%s", refBit[r], levName[l]),
                            Form("candidates, scaled bit %d, %s;E_{T} [GeV];centrality [%%]", refBit[r], levName[l]), 45, 5, 50, 80, 0, 80);
      hFired[r][l] = new TH2D(Form("h_trig_fired_ref%d_%s", refBit[r], levName[l]),
                              Form("candidates, scaled bit %d, live bit 23, %s;E_{T} [GeV];centrality [%%]", refBit[r], levName[l]), 45, 5, 50, 80, 0, 80);
    }
  // per-run numbers (labelled bins)
  const char* infoName[] = {"run", "exposure", "parts", "parts with exposure", "live12", "live14", "live23", "scaled12", "scaled14",
                            "scaled23", "ref12 events", "ref14 events", "ref12 events live23", "ref14 events live23", "bit23 events"};
  const int nInfo = sizeof(infoName) / sizeof(infoName[0]);
  TH1D* hInfo = new TH1D("h_run_info", "per-run numbers;;value", nInfo, 0, nInfo);
  for (int i = 0; i < nInfo; ++i) hInfo->GetXaxis()->SetBinLabel(i + 1, infoName[i]);
  auto add = [&](const char* name, double v) {
    for (int i = 0; i < nInfo; ++i) if (!strcmp(infoName[i], name)) hInfo->AddBinContent(i + 1, v);
  };
  TH1D* hEvt = new TH1D("h_ref_events", "selected reference events per class (scaled bit 12);class;events", 3, 0, 3);

  std::ifstream in(listFile);
  std::string path;
  long long nRows = 0, viewWarn = 0;
  int theRun = -1;
  bool checkedBranches = false;
  while (std::getline(in, path)) {
    if (path.empty() || path[0] == '#') continue;
    std::unique_ptr<TFile> f(TFile::Open(path.c_str()));
    if (!f || f->IsZombie()) { std::cout << "WARNING: cannot open " << path << "\n"; continue; }
    add("parts", 1);
    double prescale = NAN;
    if (auto* s = dynamic_cast<TObjString*>(f->Get("meta/trigger_run_info")))
      prescale = metajson::arrayElement(s->GetString().Data(), "prescale", kTrigBit);
    TTree* t = dynamic_cast<TTree*>(f->Get("eventTree"));
    if (!t) { std::cout << "WARNING: no eventTree in " << path << "\n"; continue; }
    if (!checkedBranches) {
      for (const char* b : {"trig_live", "trig_scaled", "gl1_live", "gl1_scaled"})
        if (!t->GetBranch(b)) { std::cout << "ERROR: branch " << b << " missing, stopping\n"; return; }
      checkedBranches = true;
    }
    const bool hasReject = t->GetBranch("evt_reject_reason") != nullptr;
    TTreeReader r(t);
    std::unique_ptr<TTreeReaderValue<int>> reject;
    if (hasReject) reject = std::make_unique<TTreeReaderValue<int>>(r, "evt_reject_reason");
    TTreeReaderValue<int> run(r, "evt_run");
    TTreeReaderArray<unsigned long long> live(r, "gl1_live");
    TTreeReaderArray<unsigned long long> scaled(r, "gl1_scaled");
    TTreeReaderValue<unsigned long long> trigLive(r, "trig_live");
    TTreeReaderValue<unsigned long long> trigScaled(r, "trig_scaled");
    TTreeReaderValue<int> mbDec(r, "cent_mb_decision");
    TTreeReaderValue<double> vtxZ(r, "vtx_z");
    TTreeReaderValue<double> cent(r, "cent_value");
    TTreeReaderValue<double> mbdQ(r, "mbd_charge_sum");
    TTreeReaderValue<double> caloTotal(r, "calo_total");
    TTreeReaderArray<double> et(r, "pho_et");
    TTreeReaderArray<double> eta(r, "pho_eta");
    TTreeReaderArray<double> npb(r, "pho_npb_score");
    TTreeReaderArray<int> idClass(r, "pho_id_class");
    TTreeReaderArray<int> isoClass(r, "pho_iso_class");
    TTreeReaderArray<double> shvEt1(r, "shv_et1");
    TTreeReaderArray<double> shvE11e33(r, "shv_e11_over_e33");
    TTreeReaderArray<double> shvE32e35(r, "shv_e32_over_e35");
    TTreeReaderArray<int> shvCEta(r, "shv_center_eta_index");
    TTreeReaderArray<int> shvCPhi(r, "shv_center_phi_index");

    step4::Span sLive[3], sScaled[3];   // bits 12, 14, 23
    const int bits[3] = {12, 14, 23};
    int partRun = -1;
    while (r.Next()) {
      if (maxEvents > 0 && nRows >= maxEvents) break;
      ++nRows;
      if (reject && **reject == 1) continue;
      if (partRun < 0) partRun = *run;
      for (int k = 0; k < 3; ++k) {
        if (live.GetSize() > (size_t)bits[k]) sLive[k].add(live[bits[k]]);
        if (scaled.GetSize() > (size_t)bits[k]) sScaled[k].add(scaled[bits[k]]);
      }
      const bool isRef[nRef] = {((*trigScaled >> 12) & 1ULL) != 0, ((*trigScaled >> 14) & 1ULL) != 0};
      const bool isPhoton = ((*trigScaled >> kTrigBit) & 1ULL) != 0;
      if (!isRef[0] && !isRef[1] && !isPhoton) continue;
      if (*mbDec != 1) continue;
      if (!std::isfinite(*vtxZ) || std::fabs(*vtxZ) > kVtxMax) continue;
      const double c = *cent - kCentShift;
      int ic = -1;
      for (int k = 0; k < 3; ++k) if (std::isfinite(c) && c >= cLo[k] && c < cHi[k]) ic = k;
      if (ic < 0) continue;
      if (!mbdband::pass(band, *mbdQ, *caloTotal)) continue;
      const bool fired = ((*trigLive >> kTrigBit) & 1ULL) != 0;
      if (isPhoton) add("bit23 events", 1);
      if (isRef[0]) { add("ref12 events", 1); hEvt->Fill(ic); if (fired) add("ref12 events live23", 1); }
      if (isRef[1]) { add("ref14 events", 1); if (fired) add("ref14 events live23", 1); }
      if (!isRef[0] && !isRef[1]) continue;

      const size_t np = et.GetSize();
      if (np == 0) continue;
      const size_t nViews = shvEt1.GetSize() / np;
      if (nViews * np != shvEt1.GetSize() || (size_t)kModelView >= nViews) { ++viewWarn; continue; }
      for (size_t i = 0; i < np; ++i) {
        if (!(std::fabs(eta[i]) < kEtaMax)) continue;
        const size_t v = nViews * i + kModelView;
        if (mask.count({shvCEta[v], shvCPhi[v]})) continue;
        // version 2 (2026-11-15): "accepted" = acceptance and mask only, as PPG12 SelectPhoton (k.accepted); the
        // preselection now applies to the tight levels only (before, it was applied to all three levels).
        const bool presel = npb[i] > 0.5 && shvEt1[v] > 0.6 && shvEt1[v] < 1.0 && shvE11e33[v] < 0.98 && shvE32e35[v] > 0.8 && shvE32e35[v] < 1.0;
        int level = 0;
        if (presel && idClass[i] == 3) level = (isoClass[i] == 2) ? 2 : 1;
        for (int rr = 0; rr < nRef; ++rr) {
          if (!isRef[rr]) continue;
          for (int l = 0; l <= level; ++l) {
            hAll[rr][l]->Fill(et[i], c);
            if (fired) hFired[rr][l]->Fill(et[i], c);
          }
        }
      }
    }
    if (partRun > 0) {
      theRun = partRun;
      add("live12", sLive[0].value());
      add("live14", sLive[1].value());
      add("live23", sLive[2].value());
      add("scaled12", sScaled[0].value());
      add("scaled14", sScaled[1].value());
      add("scaled23", sScaled[2].value());
      if (prescale > 0 && sLive[1].value() >= 0 && sLive[1].high >= sLive[1].low) {
        add("exposure", sLive[1].value() / prescale);
        add("parts with exposure", 1);
      }
    }
    if (maxEvents > 0 && nRows >= maxEvents) break;
  }
  hInfo->SetBinContent(1, theRun);
  fout.cd();
  std::cout << "Run " << theRun << ", rows " << nRows << "\n";
  for (int i = 1; i <= nInfo; ++i) std::cout << Form("  %-22s %.10g\n", hInfo->GetXaxis()->GetBinLabel(i), hInfo->GetBinContent(i));
  std::cout << "Tight isolated candidates at 16-32 GeV, scaled bit 12: all / fired live 23\n";
  for (int k = 0; k < 3; ++k) {
    const int x1 = hAll[0][2]->GetXaxis()->FindBin(16.001), x2 = hAll[0][2]->GetXaxis()->FindBin(31.999);
    const int y1 = hAll[0][2]->GetYaxis()->FindBin(cLo[k] + 0.001), y2 = hAll[0][2]->GetYaxis()->FindBin(cHi[k] - 0.001);
    std::cout << Form("  %2.0f-%2.0f %%: %8.0f / %8.0f\n", cLo[k], cHi[k], hAll[0][2]->Integral(x1, x2, y1, y2), hFired[0][2]->Integral(x1, x2, y1, y2));
  }
  if (viewWarn) std::cout << "WARNING: " << viewWarn << " events with an unexpected shower-view layout were skipped\n";
  fout.Write();
  fout.Close();
  std::cout << "Wrote " << outFile << "\n";
}
