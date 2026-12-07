// histmaker.C: cluster pT per ABCD region from a skim_keep tree.
// Usage: root -b -q 'histmaker.C("/sphenix/tg/tg01/jets/samfred/photon_raa/keep/hadded/pp_photon_sim/run28_photonjet10.root")'
//
// The sample is read from the file path, which works for
//   keep/hadded/<lane>.root                    (one file per lane)
//   keep/hadded/<lane>/<sample>.root           (one file per sim sample)
//   keep/skims/<lane>/<sample or run>/skim_*.root
// The output goes to ../hists relative to this macro (photon_raa/hists), with the input's file name and
// "_hists" added before ".root" (run28_photonjet10.root -> hists/run28_photonjet10_hists.root).
//
// Au+Au (data and embedded): only events with cent_mb_decision == 1 (the MB event definition of the
// normalization, make_norm.C), and besides the class-integrated hpt<r> / hpt_truthmatched<r> also one set per
// centrality class (centrality.h): hpt<r>_c<k>, hpt_truthmatched<r>_c<k>, k = 0..4 for 0-10, 10-20, 20-40, 40-80,
// 0-80%. Au+Au DATA also drops the runs in runlists/excluded_runs_auau.txt (make_norm.C drops the same runs).

#include "centrality.h"

void histmaker(const char * infile) {

  // ---- sample information from the file name ----
  const std::vector<TString> lanes = {"auau_data", "auau_photon_embedded", "auau_inclusive_embedded", "pp_data",
                                      "pp_photon_sim", "pp_photon_di", "pp_inclusive_sim", "pp_inclusive_di"};
  TString path = infile;
  if (!path.EndsWith(".root")) { printf("histmaker: %s is not a .root file\n", infile); return; }
  TString stem = path(0, path.Length() - 5);  // path without ".root"
  std::vector<TString> parts;
  auto *toks = stem.Tokenize("/");
  for (auto *o : *toks) parts.push_back(((TObjString *)o)->GetString());
  delete toks;

  TString lane = "", sample = "all";
  for (size_t i = 0; i < parts.size(); i++) {
    for (auto &l : lanes) {
      if (parts[i] != l) continue;
      lane = l;
      if (i + 1 < parts.size()) sample = parts[i + 1];  // the sim sample (or the run number for data)
    }
  }
  if (lane == "") { printf("histmaker: no lane name (auau_data, pp_photon_sim, ...) in %s\n", infile); return; }

  const TString species = lane.BeginsWith("auau") ? "auau" : "pp";
  const bool isSim = !lane.EndsWith("_data");
  const bool isData = !isSim;
  const TString process = isData ? "data" : lane.Contains("photon") ? "photon" : "inclusive";
  const bool isDI = lane.EndsWith("_di");                   // p+p double-interaction partner samples
  const bool isEmbedded = isSim && species == "auau";       // Au+Au sim is embedded in data
  printf("histmaker: lane %s | species %s | %s | process %s | sample %s%s\n", lane.Data(), species.Data(),
         isSim ? "sim" : "data", process.Data(), sample.Data(), isDI ? " | double interaction" : isEmbedded ? " | embedded" : "");

  TFile * f = TFile::Open(infile,"READ");
  if (!f || f->IsZombie()) { printf("histmaker: cannot open %s\n", infile); return; }
  TTree * t = (TTree*)f->Get("skimTree");
  if (!t) { printf("histmaker: no skimTree in %s\n", infile); return; }

  int runnum = 0;
  bool scaled[64] = { 0 };
  bool live[64] = { 0 };
  float vz = 0;
  float t0 = 0;
  float centrality = 0;
  vector<float> * pt = 0;
  vector<float> * eta = 0;
  vector<float> * phi = 0;
  vector<float> * e = 0;
  vector<float> * bdt = 0;
  vector<float> * npb = 0;   // NPB score: high = real collision cluster (PPG12 keeps > 0.5)
  vector<float> * iso = 0;
  vector<int> * iabcd = 0;

  if (isData) {  // the run number and trigger vectors exist only in data
    t->SetBranchAddress("RunNumber", &runnum);
    t->SetBranchAddress("ScaledTriggerVector",scaled);
    t->SetBranchAddress("LiveTriggerVector",live);
  }
  t->SetBranchAddress("mbd_vz",&vz);
  t->SetBranchAddress("mbd_t0",&t0);
  t->SetBranchAddress("mbd_centrality",&centrality);
  int mbDecision = -1;  // Au+Au minimum-bias classifier (1 pass); -1 in p+p
  t->SetBranchAddress("cent_mb_decision",&mbDecision);
  const bool isAuAu = species == "auau";
  // |v_z| analysis window: Au+Au 10 cm (centrality, normalization); p+p 60 cm as PPG12 (every p+p MBD vertex in the
  // skims lies within 60 cm, so for p+p this is "has a vertex")
  const double zcut = isAuAu ? 10. : 60.;
  std::set<int> excludedRuns;  // Au+Au DATA nominal-analysis exclusions, the same list as make_norm.C
  if (isData && isAuAu) {
    const TString runlist = TString(gSystem->DirName(gSystem->GetFromPipe("readlink -f " + TString(__FILE__)))) + "/runlists/excluded_runs_auau.txt";
    excludedRuns = centrality::readRuns(runlist);
    if (excludedRuns.empty()) { printf("histmaker: no runs in %s\n", runlist.Data()); return; }
    printf("histmaker: %zu excluded Au+Au runs from %s\n", excludedRuns.size(), runlist.Data());
  }
  long nExcluded = 0, nNotMB = 0;
  t->SetBranchAddress("cluster_pt",&pt);
  t->SetBranchAddress("cluster_eta",&eta);
  t->SetBranchAddress("cluster_phi",&phi);
  t->SetBranchAddress("cluster_e",&e);
  t->SetBranchAddress("cluster_bdt",&bdt);
  t->SetBranchAddress("cluster_npb",&npb);
  t->SetBranchAddress("cluster_iso",&iso);
  t->SetBranchAddress("cluster_iabcd",&iabcd);

  // PPG12 event weights, p+p simulation only: w_event where the weight applies (w_active == 1), else 0.
  // w_active == 0 marks events outside their sample's leading-truth-pT window, whose w_event is a placeholder 1.
  // Embedded Au+Au photon samples: one weight per sample, the per-event cross section in pb (from the tree
  // producer, 2026-12-01): embeddedPhoton12 2.81394e-4, embeddedPhoton20 1.30791e-5. Applied to the per-sample
  // files only (the per-lane file mixes the samples); add_MC_hists.C sums them. The embedded jet samples have no
  // weights yet and are filled unweighted, as is data.
  const bool useWeights = isSim && species == "pp";
  double embWeight = 0;
  if (isEmbedded && process == "photon") {
    if (sample.Contains("embeddedPhoton12")) embWeight = 2.81394e-4;
    else if (sample.Contains("embeddedPhoton20")) embWeight = 1.30791e-5;
  }
  double w_event = 1;
  int w_active = 0;
  if (useWeights) {
    if (!t->GetBranch("w_event") || !t->GetBranch("w_active")) {
      printf("histmaker: %s has no w_event/w_active branches; re-skim it with the current skim_keep\n", infile);
      return;
    }
    t->SetBranchAddress("w_event",&w_event);
    t->SetBranchAddress("w_active",&w_active);
  }

  // PPG12 truth slicing (note Table 3): each photon sample keeps only events whose leading truth photon
  // (|eta| < 1.5) lies in its window, so the samples tile without overlap:
  //   photon5 [0, 14), photon10 [14, 22), photon20 [22, inf) GeV (same for the _double partners).
  // Applied to per-sample photon files; a per-lane file mixes samples, so it cannot be sliced per event.
  // The jet samples are sliced on the leading truth jet, which the skims do not store: there w_active alone
  // selects the window (w_active == 1 only inside it). Every active event lies inside its window.
  double truthLo = -1, truthHi = -1;
  if (useWeights && process == "photon") {
    if (sample.Contains("photonjet5")) { truthLo = 0; truthHi = 14; }
    else if (sample.Contains("photonjet10")) { truthLo = 14; truthHi = 22; }
    else if (sample.Contains("photonjet20")) { truthLo = 22; truthHi = 1e30; }
  }
  // Embedded Photon12/Photon20 overlap above 20 GeV: sliced at 22 GeV like PPG12's photon20 boundary,
  //   embeddedPhoton12 [0, 22), embeddedPhoton20 [22, inf). Truth photons below ~14 GeV are incomplete (the
  //   Photon12 generator threshold), which matters only for migration into the lowest reco bins.
  if (embWeight > 0) {
    if (sample.Contains("embeddedPhoton12")) { truthLo = 0; truthHi = 22; }
    else { truthLo = 22; truthHi = 1e30; }
  }
  const bool sliceTruth = truthLo >= 0;
  vector<float> * tpt = 0;
  vector<float> * teta = 0;
  vector<float> * tphi = 0;
  vector<float> * tiso = 0;  // truth isolation (R = 0.3), GeV
  if (isSim) {  // truth photons: slicing and the truth-matched ABCD histograms
    t->SetBranchAddress("truth_photon_pt",&tpt);
    t->SetBranchAddress("truth_photon_eta",&teta);
    t->SetBranchAddress("truth_photon_phi",&tphi);
    t->SetBranchAddress("truth_photon_iso",&tiso);
  }
  if (sliceTruth) {
    printf("histmaker: leading truth photon (|eta| < 1.5) window [%g, %g) GeV\n", truthLo, truthHi);
  } else if (useWeights && process == "photon") {
    printf("histmaker: %s is not a single photon sample: no truth-pT window applied (w_active only)\n", sample.Data());
  }
  long nOutWindow = 0, nInactiveInWindow = 0;

  // ---- output: ../hists relative to this macro, same name as the input with "_hists" before ".root" ----
  const TString outdir = TString(gSystem->DirName(gSystem->DirName(gSystem->GetFromPipe("readlink -f " + TString(__FILE__))))) + "/hists";
  gSystem->mkdir(outdir, true);
  const TString outfile = outdir + "/" + gSystem->BaseName(stem) + "_hists.root";
  TFile * fout = TFile::Open(outfile, "RECREATE");
  if (!fout || fout->IsZombie()) { printf("histmaker: cannot create %s\n", outfile.Data()); return; }

  const double kNpbCut = 0.5;  // cluster_npb > 0.5, as PPG12
  const int nptbins = 10;
  float ptbins[nptbins + 1] = {10, 12, 14, 16, 18, 20, 22, 24, 26, 28, 32};

  TH1D * hpt[4];
  for (int i = 0; i < 4; i++) {
    hpt[i] = new TH1D(Form("hpt%i",i),";cluster pT;counts",nptbins,ptbins);
    hpt[i]->Sumw2();
  }
  // Simulation only: the truth-matched subset (cluster within DeltaR < 0.1 of the event's leading truth photon,
  // as PPG18's unfolder::check_match), the signal template for puritymaker.C's leakage fractions.
  TH1D * hpt_tm[4] = {nullptr, nullptr, nullptr, nullptr};
  if (isSim) {
    for (int i = 0; i < 4; i++) {
      hpt_tm[i] = new TH1D(Form("hpt_truthmatched%i",i),";cluster pT;counts",nptbins,ptbins);
      hpt_tm[i]->Sumw2();
    }
  }
  // Au+Au only: the same per centrality class (centrality.h), hptc[k][r] = hpt<r>_c<k>
  const int ncl = isAuAu ? centrality::nclass : 0;
  std::vector<std::array<TH1D *, 4>> hptc(ncl), hptc_tm(ncl);
  for (int k = 0; k < ncl; k++) {
    for (int i = 0; i < 4; i++) {
      hptc[k][i] = new TH1D(Form("hpt%i%s", i, centrality::suffix(k).Data()),
                            Form("%s;cluster pT;counts", centrality::label(k).Data()), nptbins, ptbins);
      hptc[k][i]->Sumw2();
      hptc_tm[k][i] = nullptr;
      if (isSim) {
        hptc_tm[k][i] = new TH1D(Form("hpt_truthmatched%i%s", i, centrality::suffix(k).Data()),
                                 Form("%s;cluster pT;counts", centrality::label(k).Data()), nptbins, ptbins);
        hptc_tm[k][i]->Sumw2();
      }
    }
  }

  TH2D * hetaphi[4];
  for (int i = 0; i < 4; i++) {
    hetaphi[i] = new TH2D(Form("hetaphi%i",i),";cluster eta;cluster phi",100,-0.7,0.7,100,-M_PI,M_PI);
    hetaphi[i]->Sumw2();
  }
  // Trigger bits (data only; simulation has no trigger vectors). Checked by name in the skims' meta/trigger_selection,
  // constant over all runs of each species (the photon trigger is disabled in some runs, which then contribute nothing):
  //   p+p:   reference 10 "MBD N&S >= 1", photon 30 "Photon 4 GeV" (PPG12 nominal)
  //   Au+Au: reference 14 "MBD N&S >= 2, vtx < 150 cm", photon 23 "Photon 12 GeV + MBD NS >= 2, vtx < 150 cm" (runs >= 68220)
  // Trigger efficiency as PPG12 Eq. 2: N(scaled[ref] && live[photon]) / N(scaled[ref]).
  const int refBit = species == "pp" ? 10 : 14;
  const int phoBit = species == "pp" ? 30 : 23;
  TH1D * htrigeffnum = new TH1D("htrigeffnum", ";cluster pT;counts",50,0,50);
  TH1D * htrigeffden = new TH1D("htrigeffden", ";cluster pT;counts",50,0,50);

  // ---- simulation: efficiency x bin migration (compute_raa.C) ----
  // Truth signal photon: |eta| < 0.7 (the cluster acceptance) and truth isolation < 4 GeV (R = 0.3).
  //   htruth_sig[_c<k>]  truth signal photons per truth-pT bin. p+p: every event (weighted), BEFORE the vertex cut,
  //                      so the vertex-finding efficiency is part of the efficiency; Au+Au: the analysis events
  //                      (MB, |v_z| < 10 cm), per class.
  //   hresp_A[_c<k>]     reco pT (analysis bins) vs truth pT of truth signal photons whose closest cluster
  //                      (npb > 0.5, DeltaR < 0.1) is in region A, in analysis events (|v_z| < 10 cm)
  //   hresp_any[_c<k>]   the same for a matched cluster in any region or unclassified (reconstruction only)
  //   hvtx_sim           events (weighted): bin 1 all, bin 2 with a vertex, bin 3 |v_z| < 10 cm; p+p uses
  //                      f_z = bin3/bin2 to turn the all-z truth count into the |z| < 10 cm one
  const int ntbins = 15;
  double tbins[ntbins + 1] = {5, 8, 10, 12, 14, 16, 18, 20, 22, 24, 26, 28, 32, 40, 50, 70};
  double rbins[nptbins + 1];
  for (int b = 0; b <= nptbins; b++) rbins[b] = ptbins[b];
  const int nEffSets = isSim ? 1 + ncl : 0;  // [0] class-integrated, [1 + k] class k
  std::vector<TH1D *> htruth(nEffSets);
  std::vector<TH2D *> hrespA(nEffSets), hrespAny(nEffSets);
  for (int s = 0; s < nEffSets; s++) {
    const TString sfx = s == 0 ? TString("") : centrality::suffix(s - 1);
    htruth[s] = new TH1D("htruth_sig" + sfx, ";truth photon pT [GeV];truth signal photons", ntbins, tbins);
    hrespA[s] = new TH2D("hresp_A" + sfx, ";cluster pT [GeV];truth photon pT [GeV]", nptbins, rbins, ntbins, tbins);
    hrespAny[s] = new TH2D("hresp_any" + sfx, ";cluster pT [GeV];truth photon pT [GeV]", nptbins, rbins, ntbins, tbins);
    htruth[s]->Sumw2(), hrespA[s]->Sumw2(), hrespAny[s]->Sumw2();
  }
  TH1D * hvtx = isSim ? new TH1D("hvtx_sim", ";;events", 3, 0, 3) : nullptr;
  if (hvtx) {
    hvtx->Sumw2();
    hvtx->GetXaxis()->SetBinLabel(1, "all");
    hvtx->GetXaxis()->SetBinLabel(2, "vertex");
    hvtx->GetXaxis()->SetBinLabel(3, Form("|v_{z}| < %g", zcut));
  }
  auto isSignal = [&](size_t k) { return fabs(teta->at(k)) < 0.7 && tiso->at(k) < 4; };
  // truth denominators of this event in the class-integrated set and the event's class
  auto fillTruth = [&](double w, double pct) {
    for (size_t k = 0; k < tpt->size(); k++) {
      if (!isSignal(k)) continue;
      htruth[0]->Fill(tpt->at(k), w);
      for (int c = 0; c < ncl; c++) if (centrality::inClass(c, pct)) htruth[1 + c]->Fill(tpt->at(k), w);
    }
  };
  // response: each truth signal photon with its closest cluster within DeltaR < 0.1
  auto fillResponse = [&](double w, double pct) {
    for (size_t k = 0; k < tpt->size(); k++) {
      if (!isSignal(k)) continue;
      int best = -1;
      double bestDr = 0.1;
      for (size_t i = 0; i < pt->size(); i++) {
        if (npb->at(i) < 0.5 || fabs(eta->at(i)) > 1.1) continue;
        const double dr = sqrt(pow(eta->at(i) - teta->at(k), 2) + pow(TVector2::Phi_mpi_pi(phi->at(i) - tphi->at(k)), 2));
        if (dr < bestDr) bestDr = dr, best = i;
      }
      if (best < 0) continue;
      const bool inA = iabcd->at(best) == 0;
      for (int s = 0; s < nEffSets; s++) {
        if (s > 0 && !centrality::inClass(s - 1, pct)) continue;
        hrespAny[s]->Fill(pt->at(best), tpt->at(k), w);
        if (inA) hrespA[s]->Fill(pt->at(best), tpt->at(k), w);
      }
    }
  };

  int nentries = t->GetEntries();
  for (int e = 0; e < nentries; e++) {
    t->GetEntry(e);
    if (isData && isAuAu && excludedRuns.count(runnum)) { ++nExcluded; continue; }

    float maxpt = 0;
    for (int i = 0; i < pt->size(); i++) {
      if (fabs(eta->at(i)) < 1.1 && pt->at(i) > maxpt) maxpt = pt->at(i);
    }
    
    if (isData && scaled[refBit]) htrigeffden->Fill(maxpt);
    if (isData && scaled[refBit] && live[phoBit]) htrigeffnum->Fill(maxpt);

    if (isData && !scaled[phoBit]) continue;  // photon-triggered events (data only)
    if (isAuAu && mbDecision != 1) { ++nNotMB; continue; }  // Au+Au MB event definition (as the normalization)
    if (sliceTruth) {
      float lead = 0;  // leading truth photon pT within |eta| < 1.5 (0 if none)
      for (size_t k = 0; k < tpt->size(); k++) {
        if (fabs(teta->at(k)) < 1.5 && tpt->at(k) > lead) lead = tpt->at(k);
      }
      if (!(lead >= truthLo && lead < truthHi)) { ++nOutWindow; continue; }
      if (useWeights && w_active != 1) ++nInactiveInWindow;
    }
    const double w = useWeights ? (w_active == 1 ? w_event : 0.) : embWeight > 0 ? embWeight : 1.;  // inactive: PPG12 weight 0
    if (w == 0) continue;
    const double pct = centrality::percentile(centrality);  // -1 if invalid
    if (isSim) {
      hvtx->Fill(0.5, w);
      if (std::isfinite(vz)) hvtx->Fill(1.5, w);
      if (fabs(vz) < zcut) hvtx->Fill(2.5, w);
      if (!isAuAu) fillTruth(w, pct);  // p+p: all z, vertex or not
    }
    if (!(fabs(vz) < zcut)) continue;  // written this way so a NaN vertex (no MBD vertex, ~27% of p+p) is also rejected
    if (isSim) {
      if (isAuAu) fillTruth(w, pct);  // Au+Au: the analysis events
      fillResponse(w, pct);
    }
    int ilead = -1;  // leading truth photon (any eta, as PPG18's maxpho_truth)
    if (isSim) {
      for (size_t k = 0; k < tpt->size(); k++) {
        if (ilead < 0 || tpt->at(k) > tpt->at(ilead)) ilead = k;
      }
    }
    for (int i = 0; i < pt->size(); i++) {
      if (npb->at(i) < 0.5) continue;  // NPB BDT: keep real collision clusters (PPG12); a NaN score also fails
      if (fabs(eta->at(i)) > 1.1) continue;
      const int r = iabcd->at(i);
      if (r == -1) continue;
      hpt[r]->Fill(pt->at(i), w);
      hetaphi[r]->Fill(eta->at(i),phi->at(i));
      bool matched = false;
      if (ilead >= 0) {
        const double dphi = TVector2::Phi_mpi_pi(phi->at(i) - tphi->at(ilead));
        const double deta = eta->at(i) - teta->at(ilead);
        matched = sqrt(deta*deta + dphi*dphi) < 0.1;
        if (matched) hpt_tm[r]->Fill(pt->at(i), w);
      }
      for (int k = 0; k < ncl; k++) {
        if (!centrality::inClass(k, pct)) continue;
        hptc[k][r]->Fill(pt->at(i), w);
        if (matched) hptc_tm[k][r]->Fill(pt->at(i), w);
      }
    }
  }
  if (isAuAu) printf("histmaker: %ld events in excluded runs, %ld photon-sample events without cent_mb_decision == 1 dropped\n", nExcluded, nNotMB);

  // sample information, stored with the histograms
  fout->cd();
  TNamed("input", infile).Write();
  TNamed("lane", lane.Data()).Write();
  TNamed("species", species.Data()).Write();
  TNamed("vz_cut", Form("|v_z| < %g cm", zcut)).Write();
  TNamed("kind", isSim ? "sim" : "data").Write();
  TNamed("process", process.Data()).Write();
  TNamed("sample", sample.Data()).Write();
  TNamed("double_interaction", isDI ? "1" : "0").Write();
  TNamed("weighted", (useWeights || embWeight > 0) ? "1" : "0").Write();
  if (embWeight > 0) TNamed("embedded_weight_pb", Form("%g", embWeight)).Write();
  TNamed("npb_cut", Form("cluster_npb > %g", kNpbCut)).Write();
  TNamed("truth_window", sliceTruth ? Form("leading truth photon |eta|<1.5 in [%g, %g) GeV", truthLo, truthHi) : "none").Write();
  if (sliceTruth)
    printf("histmaker: %ld events (|vz| < 60) outside the truth window; %ld inside it without a PPG12 weight (w_active 0, weight 0)\n",
           nOutWindow, nInactiveInWindow);
  // the skim's event counts (bin 1 = events in the sample), used to normalize when samples are combined
  if (TH1 * hev = (TH1*)f->Get("hEvents")) { fout->cd(); hev->Clone("hEvents")->Write(); }
  for (int i = 0; i < 4; i++) {
    hpt[i]->Write();
    hetaphi[i]->Write();
  }
  htrigeffnum->Write();
  htrigeffden->Write();
  if (isSim) for (int i = 0; i < 4; i++) hpt_tm[i]->Write();
  for (int k = 0; k < ncl; k++) {
    for (int i = 0; i < 4; i++) {
      hptc[k][i]->Write();
      if (isSim) hptc_tm[k][i]->Write();
    }
  }
  for (int s = 0; s < nEffSets; s++) htruth[s]->Write(), hrespA[s]->Write(), hrespAny[s]->Write();
  if (hvtx) hvtx->Write();
  if (isSim) TNamed("truth_signal", "|eta| < 0.7, truth_photon_iso < 4 GeV; p+p denominator before the vertex cut").Write();
  if (isAuAu) {
    TNamed("mb_selection", "cent_mb_decision == 1").Write();
    TNamed("centrality_classes", "hpt<r>_c<k>: k = 0..4 for 0-10, 10-20, 20-40, 40-80, 0-80% (centrality.h)").Write();
  }
  if (isData && isAuAu) TNamed("excluded_runs", Form("%zu runs in runlists/excluded_runs_auau.txt", excludedRuns.size())).Write();
  fout->Close();
  f->Close();
  printf("histmaker: wrote %s\n", outfile.Data());
}
