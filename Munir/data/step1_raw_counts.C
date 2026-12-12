// step1_raw_counts.C — Step 1: ABCD photon counts in Au+Au data (one run per job)
//
// Events : not rejected before reconstruction (evt_reject_reason != 1, where the branch exists), scaled trigger bit 23
//          (Photon 12 GeV + MBD N&S >= 2), cent_mb_decision == 1, finite |z_vtx| <= 10 cm, centrality class
//          (cent_value - 0.5, classes of common/CentClasses.h), inside the MBD-calo band (family "data").
// Photons: |eta| < 0.7, 15 <= E_T < 34 GeV, centre tower of the H0 shower view not in the tower mask, common cuts
//          (pho_npb_score > 0.5, 0.6 < et1 < 1, e11/e33 < 0.98, 0.8 < e32/e35 < 1).
// ID     : option 0 (nominal) tight = pho_id_class 3, non-tight = 1; option 1 = BDT score with fixed lines.
// Isol.  : pho_iso_class 2 isolated, 0 non-isolated.
// Regions: A tight iso, B tight non-iso, C non-tight iso, D non-tight non-iso.
// Output : h_<A|B|C|D>_<lo>_<hi> (reco E_T bins 15 17 19 21 23 25 27 31 34), h_events per class, a full cut flow in the
//          log; with variants = 1 the same histograms for the working points of common/WpVariants.h in wp_<name>/.
//
// Usage: root -l -b -q 'data/step1_raw_counts.C("<run list>","<out.root>",0,"<mask>","<band yaml>",-1,1)'

#include <TChain.h>
#include <TDirectory.h>
#include <TFile.h>
#include <TH1D.h>
#include <TString.h>
#include <TTreeReader.h>
#include <TTreeReaderArray.h>
#include <TTreeReaderValue.h>

#include "../common/CentClasses.h"

#include <cmath>
#include <fstream>
#include <iostream>
#include <map>
#include <memory>
#include <set>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include "../common/WpVariants.h"
#include "../common/MbdCaloBand.h"
#include "../common/TowerMask.h"
#include "../common/Binning.h"


void step1_raw_counts(const char* listFile, const char* outFile = "output/step1.root",
                      int option = 0,   // 0: stored classes (pho_id_class), 1: BDT score with the treetohists.yaml lines
                      const char* maskFile = "",
                      const char* bandFile = "",   // "" = producer's frozen band; else YAML of mbdcalo_derive.C
                      long long maxEvents = -1,
                      int variants = 0)   // 1: also the working-point variations (wp_variants.h)
{
  // ---------------- cuts ----------------
  const int    kTrigBit   = 23;     // Photon 12 GeV + MBD N&S >= 2
  const double kVtxMax    = 10.0;   // cm
  const double kEtaMax    = 0.7;
  const double kCentShift = 0.5;    // cent_value k is the (k-1)-k % slice: use its centre
  const int    kModelView = 1;      // CHECK: index of the H0 shower view (order H70, H0, G70, G0, O70, O0, R70)
  // the lines of option 1, TreeToHists/config/treetohists.yaml
  const double kTightA = 0.7271262500094734, kTightB = 0.0011585440145489856;
  const double kNtHiA  = 0.632344067109779,  kNtHiB  = 0.0016043684170035637, kNtLow = 0.1;

  // ---------------- tower mask ----------------
  const towermask::Mask mask = towermask::read(maskFile);
  std::cout << "Tower mask: " << mask.size() << " towers from " << maskFile << "\n";
  if (mask.empty()) { std::cout << "ERROR: empty tower mask, stopping\n"; return; }

  // ---------------- MBD-calorimeter band ----------------
  mbdband::Band band = mbdband::frozenData();
  if (bandFile && bandFile[0]) {
    if (!mbdband::readBand(bandFile, "data", band)) { std::cout << "ERROR: cannot read the data band from " << bandFile << "\n"; return; }
    std::cout << "MBD-calo band: " << bandFile << " (data)\n";
  } else {
    std::cout << "MBD-calo band: frozen mbd_calo_cubic_20261020\n";
  }

  // ---------------- input ----------------
  TChain chain("eventTree");
  std::ifstream in(listFile);
  std::string line;
  int nFiles = 0;
  std::vector<std::string> fileNames;
  while (std::getline(in, line)) {
    if (line.empty() || line[0] == '#') continue;
    chain.Add(line.c_str());
    fileNames.push_back(line);
    ++nFiles;
  }
  int coneAt = -1;
  if (variants) {
    coneAt = wpv::coneIndex(fileNames);
    if (coneAt < 0) { std::cout << "ERROR: no R = 0.3 cone index for the variants, stopping\n"; return; }
  }
  std::cout << "Files: " << nFiles << ", entries: " << chain.GetEntries() << "\n";

  // evt_reject_reason exists in collaborator_v3 only (rows of events rejected before reconstruction)
  chain.LoadTree(0);
  const bool hasReject = chain.GetBranch("evt_reject_reason") != nullptr;
  TTreeReader r(&chain);
  std::cout << "evt_reject_reason " << (hasReject ? "present (v3)" : "absent (v2): cut skipped") << "\n";
  std::unique_ptr<TTreeReaderValue<int>> rejectReason;
  if (hasReject) rejectReason = std::make_unique<TTreeReaderValue<int>>(r, "evt_reject_reason");
  TTreeReaderValue<unsigned long long> trigScaled(r, "trig_scaled");
  TTreeReaderValue<int>                mbDec(r, "cent_mb_decision");
  TTreeReaderValue<double>             vtxZ(r, "vtx_z");
  TTreeReaderValue<double>             cent(r, "cent_value");
  TTreeReaderValue<double>             mbdQ(r, "mbd_charge_sum");
  TTreeReaderValue<double>             caloTotal(r, "calo_total");

  TTreeReaderArray<double> et(r, "pho_et");
  TTreeReaderArray<double> eta(r, "pho_eta");
  TTreeReaderArray<double> npb(r, "pho_npb_score");
  TTreeReaderArray<int>    idClass(r, "pho_id_class");
  TTreeReaderArray<int>    isoClass(r, "pho_iso_class");
  TTreeReaderArray<double> bdt(r, "pho_bdt_score");
  TTreeReaderArray<double> shvEt1(r, "shv_et1");
  TTreeReaderArray<double> shvE11e33(r, "shv_e11_over_e33");
  TTreeReaderArray<double> shvE32e35(r, "shv_e32_over_e35");
  TTreeReaderArray<int>    shvCEta(r, "shv_center_eta_index");
  TTreeReaderArray<int>    shvCPhi(r, "shv_center_phi_index");
  std::unique_ptr<TTreeReaderArray<double>> cone;
  if (variants) cone = std::make_unique<TTreeReaderArray<double>>(r, "isow_cone_sum");

  // ---------------- output ----------------
  // classes of cent_classes.h (2026-12-06): 0-20, 20-50, 50-80 % as before, plus 0-10, 10-30, 30-50 % (Sam's scheme)
  constexpr int nCent = centcls::kN;
  const double* cLo = centcls::kLo;
  const double* cHi = centcls::kHi;
  const double* edges = bins::reco().data();   // common/Binning.h
  const int nBins = (int)bins::reco().size() - 1;
  const char* reg[4]  = {"A", "B", "C", "D"};
  const char* regT[4] = {"tight iso", "tight non-iso", "non-tight iso", "non-tight non-iso"};

  TFile fout(outFile, "RECREATE");
  TH1D* h[4][nCent];
  for (int k = 0; k < 4; ++k)
    for (int c = 0; c < nCent; ++c) {
      TString tag = Form("%d_%d", (int)cLo[c], (int)cHi[c]);
      h[k][c] = new TH1D(Form("h_%s_%s", reg[k], tag.Data()),
                         Form("%s, %s%%;E_{T} [GeV];photons", regT[k], tag.Data()), nBins, edges);
    }
  // working-point variants: the same names in wp_<name>
  const auto& wps = wpv::variants();
  const int nVar = variants ? (int)wps.size() : 0;
  std::vector<std::vector<std::vector<TH1D*>>> hv(nVar, std::vector<std::vector<TH1D*>>(4, std::vector<TH1D*>(nCent, nullptr)));
  for (int w = 0; w < nVar; ++w) {
    TDirectory* d = fout.mkdir(Form("wp_%s", wps[w].name));
    d->cd();
    for (int k = 0; k < 4; ++k)
      for (int c = 0; c < nCent; ++c) {
        TString tag = Form("%d_%d", (int)cLo[c], (int)cHi[c]);
        hv[w][k][c] = new TH1D(Form("h_%s_%s", reg[k], tag.Data()), Form("%s, %s%%, %s;E_{T} [GeV];photons", regT[k], tag.Data(), wps[w].name),
                               nBins, edges);
      }
    fout.cd();
  }
  long long nVarCands = 0, nVarNoCone = 0;
  // Keep the step-1 names of version 1 for region A
  TH1D* hEvt     = new TH1D("h_events",          "selected events per class;class;events", nCent, 0, nCent);
  TH1D* hEvtPre  = new TH1D("h_events_precalo",  "events per class before the MBD-calo cut;class;events", nCent, 0, nCent);
  TH1D* hEvtCalo = new TH1D("h_events_calofail", "events per class failing the MBD-calo cut;class;events", nCent, 0, nCent);

  std::map<std::string, long long> ev, ph;
  const char* evSteps[] = {"all", "not rejected", "trigger bit 23", "mb classifier", "finite |z|<10",
                           "centrality 0-80", "MBD-calo band"};
  const char* phSteps[] = {"candidates", "|eta|<0.7", "ET 15-34", "tower mask", "common cuts", "tight or non-tight",
                           "iso or non-iso"};

  long long n = 0, viewWarn = 0;
  while (r.Next()) {
    if (maxEvents > 0 && n >= maxEvents) break;
    ++n;
    ev["all"]++;
    if (rejectReason && **rejectReason == 1) continue;
    ev["not rejected"]++;
    if (!((*trigScaled >> kTrigBit) & 1ULL)) continue;
    ev["trigger bit 23"]++;
    if (*mbDec != 1) continue;
    ev["mb classifier"]++;
    if (!std::isfinite(*vtxZ) || std::fabs(*vtxZ) > kVtxMax) continue;   // |z| <= 10 inclusive, as HasVertex
    ev["finite |z|<10"]++;
    const double c = *cent - kCentShift;
    const std::vector<int> ics = centcls::classesOf(c);   // one class of each scheme (cent_classes.h)
    if (ics.empty()) continue;
    ev["centrality 0-80"]++;
    for (int ic : ics) hEvtPre->Fill(ic);
    if (!mbdband::pass(band, *mbdQ, *caloTotal)) { for (int ic : ics) hEvtCalo->Fill(ic); continue; }
    ev["MBD-calo band"]++;
    for (int ic : ics) hEvt->Fill(ic);

    const size_t np = et.GetSize();
    if (np == 0) continue;
    const size_t nViews = shvEt1.GetSize() / np;
    if (nViews * np != shvEt1.GetSize() || (size_t)kModelView >= nViews) { ++viewWarn; continue; }

    for (size_t i = 0; i < np; ++i) {
      ph["candidates"]++;
      if (!(std::fabs(eta[i]) < kEtaMax)) continue;
      ph["|eta|<0.7"]++;
      if (!(et[i] >= edges[0] && et[i] < edges[nBins])) continue;
      ph["ET 15-34"]++;
      const size_t v = nViews * i + kModelView;
      if (mask.count({shvCEta[v], shvCPhi[v]})) continue;
      ph["tower mask"]++;
      if (!(npb[i] > 0.5 && shvEt1[v] > 0.6 && shvEt1[v] < 1.0 && shvE11e33[v] < 0.98 &&
            shvE32e35[v] > 0.8 && shvE32e35[v] < 1.0)) continue;   // strict windows, as Classify
      ph["common cuts"]++;

      // working-point variants (lines in c = cent_value, the producer's coordinate)
      if (nVar > 0) {
        const size_t nRadii = cone->GetSize() / np;
        const double cs = (nRadii * np == cone->GetSize() && (size_t)coneAt < nRadii) ? (*cone)[nRadii * i + coneAt] : NAN;
        if (!std::isfinite(cs)) ++nVarNoCone;
        ++nVarCands;
        for (int w = 0; w < nVar; ++w) {
          const int kr = wpv::regionOf(wps[w], bdt[i], cs, *cent);
          if (kr >= 0) for (int ic : ics) hv[w][kr][ic]->Fill(et[i]);
        }
      }

      int id = -1;  // 1 tight, 0 non-tight
      if (option == 0) {
        if (idClass[i] == 3) id = 1;
        else if (idClass[i] == 1) id = 0;
      } else if (std::isfinite(bdt[i])) {
        if (bdt[i] > kTightA + kTightB * c) id = 1;
        else if (bdt[i] > kNtLow && bdt[i] < kNtHiA + kNtHiB * c) id = 0;
      }
      if (id < 0) continue;
      ph["tight or non-tight"]++;
      int iso = -1;  // 1 isolated, 0 non-isolated (class 1 = gap, -1 = invalid)
      if (isoClass[i] == 2) iso = 1;
      else if (isoClass[i] == 0) iso = 0;
      if (iso < 0) continue;
      ph["iso or non-iso"]++;

      const int k = (id == 1) ? (iso == 1 ? 0 : 1) : (iso == 1 ? 2 : 3);
      for (int ic : ics) h[k][ic]->Fill(et[i]);
    }
  }

  // ---------------- report ----------------
  std::cout << "\nOption " << option << (option == 0 ? " (stored classes: pho_id_class)" : " (pho_bdt_score lines)") << "\n";
  std::cout << "\nEvent cut flow\n";
  for (auto s : evSteps) std::cout << Form("  %-24s %12lld\n", s, ev[s]);
  std::cout << "\nMBD-calo cut, share of events removed per class (PPG12 working point: 0.6 / 8.1 / 13.6 %)\n";
  for (int c = 0; c < nCent; ++c) {
    const double pre = hEvtPre->GetBinContent(c + 1);
    std::cout << Form("  %2.0f-%2.0f%%  %10.0f events, removed %.1f %%\n", cLo[c], cHi[c], pre,
                      pre > 0 ? 100. * hEvtCalo->GetBinContent(c + 1) / pre : 0.);
  }
  std::cout << "\nPhoton cut flow\n";
  for (auto s : phSteps) std::cout << Form("  %-24s %12lld\n", s, ph[s]);
  for (int k = 0; k < 4; ++k) {
    std::cout << "\nRegion " << reg[k] << " (" << regT[k] << ")\n  bin       ";
    for (int c = 0; c < nCent; ++c) std::cout << Form("%8d-%d%%", (int)cLo[c], (int)cHi[c]);
    std::cout << "\n";
    for (int b = 1; b <= nBins; ++b) {
      std::cout << Form("  %2.0f-%2.0f GeV", edges[b - 1], edges[b]);
      for (int c = 0; c < nCent; ++c) std::cout << Form("%11.0f", h[k][c]->GetBinContent(b));
      std::cout << "\n";
    }
  }
  for (int w = 0; w < nVar; ++w) {
    std::cout << "\nVariant " << wps[w].name << ": A / B / C / D per class";
    for (int c = 0; c < nCent; ++c)
      std::cout << Form("   %d-%d%%: %.0f / %.0f / %.0f / %.0f", (int)cLo[c], (int)cHi[c], hv[w][0][c]->Integral(), hv[w][1][c]->Integral(),
                        hv[w][2][c]->Integral(), hv[w][3][c]->Integral());
  }
  if (nVar > 0) std::cout << "\nVariants: " << nVarCands << " candidates after the common cuts, " << nVarNoCone << " without a cone sum\n";
  if (viewWarn) std::cout << "\nWARNING: " << viewWarn << " events with an unexpected shower-view layout were skipped\n";

  fout.Write();
  fout.Close();
  std::cout << "\nWrote " << outFile << "\n";
}
