// mask_fill.C — input of the hot and cold tower mask
//
// Occupancy maps (96 eta rows x 256 phi columns) of the centre tower of the H0 shower view of every photon candidate
// that passes the common cuts with E_T >= 9 GeV:
//   h_tower_sel : scaled bit trigBit, |z| <= 60 cm, class 0-80 %, |eta| < etaMax
//   h_tower_z60 : scaled bit trigBit, |z| < 60 cm, all centralities and eta
//   h_tower_ana : the analysis events (bit trigBit, minimum-bias decision, |z| <= 10 cm, 0-80 %), all eta
// and the same in E_T bins 9-15, 15-25, 25-35 GeV (h_tower_z60_et<k>, h_tower_ana_et<k>).
//
// Usage: root -l -b -q 'calib/mask_fill.C("<list>","<out.root>",23)'

#include <TChain.h>
#include <TFile.h>
#include <TH2D.h>
#include <TString.h>
#include <TTreeReader.h>
#include <TTreeReaderArray.h>
#include <TTreeReaderValue.h>

#include <cmath>
#include <fstream>
#include <iostream>
#include <memory>
#include <string>

void mask_fill(const char* listFile, const char* outFile, int trigBit = 23, double etaMax = 0.7, long long maxEvents = -1)
{
  const int kTrigBit = trigBit, kModelView = 1;   // H0
  const double kMinEt = 9.0;

  TChain chain("eventTree");
  {
    std::ifstream in(listFile);
    std::string l;
    while (std::getline(in, l)) if (!l.empty() && l[0] != '#') chain.Add(l.c_str());
  }
  std::cout << "DATA: " << chain.GetNtrees() << " files, " << chain.GetEntries() << " entries\n";

  chain.LoadTree(0);
  const bool hasReject = chain.GetBranch("evt_reject_reason") != nullptr;
  TTreeReader r(&chain);
  std::unique_ptr<TTreeReaderValue<int>> rejectReason;
  if (hasReject) rejectReason = std::make_unique<TTreeReaderValue<int>>(r, "evt_reject_reason");
  TTreeReaderValue<unsigned long long> trigScaled(r, "trig_scaled");
  TTreeReaderValue<int>    mbDec(r, "cent_mb_decision");
  TTreeReaderValue<double> vtxZ(r, "vtx_z");
  TTreeReaderValue<double> cent(r, "cent_value");
  TTreeReaderArray<double> et(r, "pho_et");
  TTreeReaderArray<double> eta(r, "pho_eta");
  TTreeReaderArray<double> npb(r, "pho_npb_score");
  TTreeReaderArray<double> sEt1(r, "shv_et1"), sE11e33(r, "shv_e11_over_e33"), sE32e35(r, "shv_e32_over_e35");
  TTreeReaderArray<int>    sCEta(r, "shv_center_eta_index"), sCPhi(r, "shv_center_phi_index");

  TFile fout(outFile, "RECREATE");
  TH2D* hSel = new TH2D("h_tower_sel", Form("centre towers, PPG12 scan selection, bit %d;ieta;iphi", kTrigBit), 96, 0, 96, 256, 0, 256);
  TH2D* hZ60 = new TH2D("h_tower_z60", Form("centre towers, common, bit %d, |z|<60 cm;ieta;iphi", kTrigBit), 96, 0, 96, 256, 0, 256);
  TH2D* hAna = new TH2D("h_tower_ana", "centre towers, common, analysis events;ieta;iphi", 96, 0, 96, 256, 0, 256);
  const double kEtEdge[4] = {9., 15., 25., 35.};
  TH2D *hZ60Et[3], *hAnaEt[3];
  for (int k = 0; k < 3; ++k) {
    hZ60Et[k] = new TH2D(Form("h_tower_z60_et%d", k), Form("centre towers, common, bit %d, |z|<60 cm, %.0f <= E_{T} < %.0f GeV;ieta;iphi", kTrigBit, kEtEdge[k], kEtEdge[k + 1]), 96, 0, 96, 256, 0, 256);
    hAnaEt[k] = new TH2D(Form("h_tower_ana_et%d", k), Form("centre towers, common, analysis events, %.0f <= E_{T} < %.0f GeV;ieta;iphi", kEtEdge[k], kEtEdge[k + 1]), 96, 0, 96, 256, 0, 256);
  }

  long long n = 0, nFill = 0, nOut = 0;
  while (r.Next()) {
    if (maxEvents > 0 && n >= maxEvents) break;
    ++n;
    if (rejectReason && **rejectReason == 1) continue;
    if (!((*trigScaled >> kTrigBit) & 1ULL)) continue;
    if (!std::isfinite(*vtxZ) || std::fabs(*vtxZ) > 60.) continue;
    const double c = *cent - 0.5;
    const bool selEvt = std::fabs(*vtxZ) <= 60. && std::isfinite(c) && c >= 0 && c < 80;
    const bool z60Evt = std::fabs(*vtxZ) < 60.;
    const bool ana = (*mbDec == 1) && std::fabs(*vtxZ) <= 10. && c >= 0 && c < 80;

    const size_t np = et.GetSize();
    if (np == 0) continue;
    const size_t nViews = sEt1.GetSize() / np;
    if (nViews * np != sEt1.GetSize() || (size_t)kModelView >= nViews) continue;
    for (size_t i = 0; i < np; ++i) {
      if (!(et[i] >= kMinEt)) continue;
      const size_t v = nViews * i + kModelView;
      if (!(npb[i] > 0.5 && sEt1[v] > 0.6 && sEt1[v] < 1.0 && sE11e33[v] < 0.98 && sE32e35[v] > 0.8 && sE32e35[v] < 1.0)) continue;
      const int ie = sCEta[v], ip = sCPhi[v];
      if (ie < 0 || ie >= 96 || ip < 0 || ip >= 256) { ++nOut; continue; }
      if (selEvt && std::fabs(eta[i]) < etaMax) hSel->Fill(ie + 0.5, ip + 0.5);
      if (z60Evt) hZ60->Fill(ie + 0.5, ip + 0.5);
      if (ana) hAna->Fill(ie + 0.5, ip + 0.5);
      for (int k = 0; k < 3; ++k)
        if (et[i] >= kEtEdge[k] && et[i] < kEtEdge[k + 1]) {
          if (z60Evt) hZ60Et[k]->Fill(ie + 0.5, ip + 0.5);
          if (ana) hAnaEt[k]->Fill(ie + 0.5, ip + 0.5);
        }
      ++nFill;
    }
  }
  std::cout << "Events read " << n << ", photons in the maps " << nFill << ", outside the tower grid " << nOut << "\n";
  fout.Write();
  fout.Close();
  std::cout << "Wrote " << outFile << "\n";
}
