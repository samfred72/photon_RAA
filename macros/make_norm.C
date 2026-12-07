// make_norm.C: event normalization of the photon-triggered samples (calculation; drawing only reads its output).
// Usage: root -b -q 'make_norm.C("auau")'   (about 15 min: reads the exposure trees of the 145 unbiased runs)
//        root -b -q 'make_norm.C("pp")'     (a few minutes)
// Output: hists/norm_<species>.root
//
// Inputs (SDCC): per-run skim_keep files  keep/skims/<species>_data/<run>/skim_<run>.root  (scalers tree, skimTree,
// hevents_ph, meta/trigger_selection) and, Au+Au only, the exposure trees of skim_v3/auau_data/<run>/skim_<run>.root
// for the unbiased runs. GL1 counts are summed per input file (max - min of each file's cumulative scaler), so
// stretches of a run without files in the trees are not counted.
// The trigger bits are those of histmaker.C (fixed numbers); each run's names are checked against them and runs
// where a name differs are counted in the summary and flagged in the per-run tree (name_ok = 0).
//
// ---- Au+Au: number of MB-equivalent events per centrality class, N_evt(c) ----
// histmaker.C selects events with the scaled photon bit 23 "Photon 12 GeV + MBD NS >= 2, vtx < 150 cm",
// cent_mb_decision == 1 (every stored event with trigger bits has it, with vtx_valid == 1) and |v_z| < 10 cm,
// minus runlists/excluded_runs_auau.txt. The photon trigger is gated by bit 14 "MBD N&S >= 2, vtx < 150 cm"
// (the MB condition), so per run the photon sample sees
//     N_MB(run) = live_14 * scaled_23 / live_23          MB-trigger crossings (photon prescale corrected)
// and the number of inelastic collisions in class c and |v_z| < 10 cm behind it is (nominal)
//     N_MB(run) * F10(run) * (width_c / 100) / eps_trig
//   eps_trig  fraction of sigma_inel the bit-14 trigger fires on, 0.70 (input from the trigger/centrality group)
//   eps_sel   fraction of sigma_inel the offline MB selection keeps, 0.90 (input). Used only in the cross-check
//             hNevt_sel = Sum N_MB F10 eps_good width_c / (100 eps_sel), a count of selected events instead
//             (eps_good: good stored events per scaled bit-14 trigger, unbiased runs)
//   F10(run) P(|v_z| < 10 | good) of the run, from its photon-triggered good events (hevents_ph); the vertex
//             distribution changes from fill to fill. F10_mb (unbiased runs, MB events) is the run-independent
//             alternative.
//   W         measured upper end of the MB percentile range (printed as a check of eps_sel): 90 + 10 * (last decile of
//             the stored MB events of the unbiased runs / mean of deciles 4-9), about 92%.
//   N_evt(c) = Sum_runs N_MB(run) * F10(run) * width_c / (100 * eps_trig)
// Stored-MB alternative (hNevt_storedMB, biased): eps_good * w_c instead of width_c / (100 eps_trig), with eps_good the
// good stored events per GL1-scaled bit-14 count and w_c the class fraction of those events in the unbiased runs.
// DST_JETCALO keeps an event only with a jet > 5 GeV or a cluster > 7 GeV, so the stored MB sample loses
// low-activity (peripheral) events; photon events (a cluster >= 10 GeV) always pass, so the photon sample is complete.
// Per-run diagnostic (tree "runs"): n_hi = photon-sample events (|v_z| < 10, MB) with a cluster pT >= 15 GeV
// (npb > 0.5, |eta| < 1.1), and store_ph = N_good(bit 23) / scaled_23; the printed rate per MB-equivalent event in the
// unbiased vs. the other runs checks that the photon sample is complete in every run.
// Output: hNevt (bins = classes 0-10, 10-20, 20-40, 40-80, 0-80%), hNevt_F10mb, hNevt_sel, hNevt_storedMB, hw (w_c), TParameters
//   eps_trig, eps_sel, W_percent, eps_good, F10_mb, F10_ph (N_MB-weighted mean of F10), N_MB_total, hcent_mb (percentile of the
//   good |v_z| < 10 stored MB events, unbiased runs), hvz_mb, heps_good_run (eps_good per unbiased run), tree runs.
//
// ---- p+p: luminosity of the photon sample with |v_z| < 10 cm ----
// histmaker.C selects the scaled photon bit 30 "Photon 4 GeV" (no MBD requirement) and |v_z| < 10 cm (a missing
// vertex fails). As qa/pp_lumi.C (PPG12): per run
//     L(run) = live_MBD * f_pileup * scaled_30 / live_30 / sigma_MBD,   MBD = bit 10 "MBD N&S >= 1"
//     f_pileup = -ln(1-p)/p, p = raw_MBD / (raw_Clock * fill_frac)
// L is all-z. The photon sample keeps only events with |v_z| < 10 cm. The vertex distribution is a beam property,
// measured per run on the photon-triggered events with an ABCD-classified cluster pT >= 10 GeV (npb > 0.5,
// |eta| < 1.1; classified clusters only exist in events with a vertex):
//     f_z(run) = N(|v_z| < 60) / N(vertex)   (p+p window 60 cm since 2026-12-03, as PPG12; ~1)
//     L_eff = Sum_runs L(run) * f_z(run)   (global f_z for runs with fewer than 50 such events)
// so (1/L_eff) N_photon(|v_z| < 10) still needs the vertex-finding efficiency of true photon events, which cannot
// be measured in data (events without a vertex have no classified clusters, and their other clusters are mostly
// non-collision background): it belongs in the simulation efficiency. eps_vtx_anycluster is kept as a diagnostic.
// Output: TParameters L_full_invmb (all-z, per-file scaler sums), L_full_span_invmb (whole-run spans, qa/pp_lumi.C),
//   L_eff_invmb, L_eff_global_invmb (one global f_z), f_z, eps_vtx_anycluster, sigma_MBD_mb, fill_frac; tree runs.

#include "centrality.h"

namespace norm {

const TString kSkimTop = "/sphenix/tg/tg01/jets/samfred/photon_raa";

// "name":[...] of meta/trigger_selection
std::vector<TString> triggerNames(TFile & f) {
  std::vector<TString> names;
  auto * s = dynamic_cast<TObjString *>(f.Get("meta/trigger_selection"));
  if (!s) return names;
  const TString j = s->GetString();
  const Ssiz_t a = j.Index("\"name\":[");
  if (a < 0) return names;
  const Ssiz_t b = j.Index("]", a);
  const TString arr = j(a + 8, b - a - 8);
  Ssiz_t pos = 0;
  while (pos < arr.Length()) {
    const Ssiz_t q0 = arr.Index("\"", pos);
    if (q0 < 0) break;
    const Ssiz_t q1 = arr.Index("\"", q0 + 1);
    names.push_back(TString(arr(q0 + 1, q1 - q0 - 1)));
    pos = q1 + 1;
  }
  return names;
}

bool nameIs(const std::vector<TString> & names, int bit, std::vector<TString> want) {
  if (bit < 0 || bit >= (int)names.size()) return false;
  for (auto & w : want) if (names[bit] == w) return true;
  return false;
}

// Per-file sums of GL1 scaler increments (max - min of each file) for bits[i]: raw, live, scaled; and the
// whole-run spans (max over files - min over files, as qa/pp_lumi.C), which also count stretches without files.
struct Counts { std::vector<double> raw, live, scaled, rawSpan, liveSpan, scaledSpan; };
Counts scalerSums(TTree * s, const std::vector<int> & bits) {
  const size_t n = bits.size();
  Counts c{std::vector<double>(n, 0), std::vector<double>(n, 0), std::vector<double>(n, 0),
           std::vector<double>(n, 0), std::vector<double>(n, 0), std::vector<double>(n, 0)};
  std::vector<ULong64_t> lo(3 * n, ~0ULL), hi(3 * n, 0);
  ULong64_t rmin[64], rmax[64], lmin[64], lmax[64], smin[64], smax[64];
  s->SetBranchAddress("raw_min", rmin), s->SetBranchAddress("raw_max", rmax);
  s->SetBranchAddress("live_min", lmin), s->SetBranchAddress("live_max", lmax);
  s->SetBranchAddress("scaled_min", smin), s->SetBranchAddress("scaled_max", smax);
  for (Long64_t k = 0; k < s->GetEntries(); ++k) {
    s->GetEntry(k);
    for (size_t i = 0; i < n; ++i) {
      const int b = bits[i];
      const ULong64_t mn[3] = {rmin[b], lmin[b], smin[b]}, mx[3] = {rmax[b], lmax[b], smax[b]};
      std::vector<double> * sum[3] = {&c.raw, &c.live, &c.scaled};
      for (int v = 0; v < 3; ++v) {
        if (mx[v] < mn[v]) continue;  // file without GL1 information
        (*sum[v])[i] += double(mx[v] - mn[v]);
        lo[3 * i + v] = std::min(lo[3 * i + v], mn[v]);
        hi[3 * i + v] = std::max(hi[3 * i + v], mx[v]);
      }
    }
  }
  for (size_t i = 0; i < n; ++i) {
    std::vector<double> * span[3] = {&c.rawSpan, &c.liveSpan, &c.scaledSpan};
    for (int v = 0; v < 3; ++v)
      if (hi[3 * i + v] >= lo[3 * i + v]) (*span[v])[i] = double(hi[3 * i + v] - lo[3 * i + v]);
  }
  s->ResetBranchAddresses();
  return c;
}

// The run numbers (directory names) under dir, ascending.
std::vector<int> runsIn(const TString & dir) {
  std::vector<int> runs;
  void * d = gSystem->OpenDirectory(dir);
  if (!d) return runs;
  while (const char * e = gSystem->GetDirEntry(d)) {
    const TString s = e;
    if (s.IsDigit()) runs.push_back(s.Atoi());
  }
  gSystem->FreeDirectory(d);
  std::sort(runs.begin(), runs.end());
  return runs;
}

// Leading cluster pT of the event (npb > 0.5, |eta| < 1.1), as histmaker.C's cluster selection.
float leadPt(const std::vector<float> * pt, const std::vector<float> * eta, const std::vector<float> * npb) {
  float m = 0;
  for (size_t i = 0; i < pt->size(); i++)
    if (npb->at(i) >= 0.5 && fabs(eta->at(i)) <= 1.1 && pt->at(i) > m) m = pt->at(i);
  return m;
}

}  // namespace norm

// ======================================================================================================== Au+Au
void normAuAu(const TString & outfile, double epsTrig, double epsSel) {
  using namespace norm;
  const TString macrodir = gSystem->DirName(gSystem->GetFromPipe("readlink -f " + TString(__FILE__)));
  const std::set<int> excluded = centrality::readRuns(macrodir + "/runlists/excluded_runs_auau.txt");
  const std::set<int> unbiased = centrality::readRuns(macrodir + "/runlists/unbiased_runs_auau.txt");
  if (excluded.empty() || unbiased.empty()) { printf("make_norm: missing run lists in %s/runlists\n", macrodir.Data()); return; }
  const TString keepDir = kSkimTop + "/keep/skims/auau_data", v3Dir = kSkimTop + "/skim_v3/auau_data";
  const std::vector<int> runs = runsIn(keepDir);
  printf("make_norm auau: %zu runs in %s, %zu excluded, %zu unbiased\n", runs.size(), keepDir.Data(), excluded.size(), unbiased.size());
  const int bMB = 14, bPh = 23;  // histmaker.C
  const std::vector<TString> nameMB = {"MBD N&S >= 2, vtx < 150 cm"};
  const std::vector<TString> namePh = {"Photon 12 GeV + MBD NS >= 2, vtx < 150 cm", "Photon 12 GeV + MBD NS >= 2"};

  TFile fo(outfile, "RECREATE");
  TTree tr("runs", "Au+Au per-run normalization inputs");
  Int_t run, isUnb, nameOk;
  Double_t live14, scaled14, live23, scaled23, nMB, nGoodPh, nGoodPh10, f10, storePh, nHi, nGood14, nGood14_10, epsRun, f10mbRun;
  tr.Branch("run", &run);
  tr.Branch("unbiased", &isUnb);
  tr.Branch("name_ok", &nameOk);         // bits 14 and 23 carry the expected names
  tr.Branch("live14", &live14);
  tr.Branch("scaled14", &scaled14);
  tr.Branch("live23", &live23);
  tr.Branch("scaled23", &scaled23);
  tr.Branch("N_MB", &nMB);               // live14 * scaled23 / live23
  tr.Branch("n_good_ph", &nGoodPh);      // good photon-triggered events, all z (hevents_ph)
  tr.Branch("n_good_ph10", &nGoodPh10);  // ... |v_z| < 10
  tr.Branch("F10", &f10);                // n_good_ph10 / n_good_ph (-1: no photon events)
  tr.Branch("store_ph", &storePh);       // n_good_ph / scaled23
  tr.Branch("n_hi", &nHi);               // photon sample (MB, |v_z| < 10) events with a cluster pT >= 15 GeV
  tr.Branch("n_good14", &nGood14);       // unbiased runs: good stored events with scaled bit 14, all z
  tr.Branch("n_good14_10", &nGood14_10); // ... |v_z| < 10
  tr.Branch("eps_good", &epsRun);        // unbiased runs: n_good14 / scaled14
  tr.Branch("F10_mb", &f10mbRun);        // unbiased runs: n_good14_10 / n_good14

  // MB events of the unbiased runs: percentile x |v_z| in the layout of skim_keep's hevents_* (x = -0.5 invalid)
  TH2D * hmb = new TH2D("hmb14_unbiased", "good events with scaled bit 14, unbiased runs;centrality percentile;|v_{z}| (cm)",
                        101, -1, 100, 60, 0, 60);
  hmb->Sumw2();
  TH1D * heps = new TH1D("heps_good_run", "unbiased runs;#varepsilon_{good} = N_{good}(bit 14) / scaled_{14};runs", 100, 0, 1);
  double sumScaled14Unb = 0, sumGood14Unb = 0, sumNMB = 0, sumNMBF10 = 0, sumNMBF10_v = 0;
  int nUsed = 0, nPh = 0, nBadName = 0, nNoFile = 0, nNoF10 = 0;
  std::vector<double> nmbRun, f10Run;
  TStopwatch sw;
  for (int r : runs) {
    run = r;
    if (excluded.count(r)) continue;
    TFile f(Form("%s/%d/skim_%d.root", keepDir.Data(), r, r), "READ");
    auto * sc = f.IsZombie() ? nullptr : dynamic_cast<TTree *>(f.Get("scalers"));
    auto * hph = f.IsZombie() ? nullptr : dynamic_cast<TH2 *>(f.Get("hevents_ph"));
    auto * st = f.IsZombie() ? nullptr : dynamic_cast<TTree *>(f.Get("skimTree"));
    if (!sc || !hph || !st) { printf("make_norm: run %d: missing scalers/hevents_ph/skimTree, skipped\n", r); ++nNoFile; continue; }
    const auto names = triggerNames(f);
    nameOk = nameIs(names, bMB, nameMB) && nameIs(names, bPh, namePh);
    if (!nameOk) ++nBadName;
    isUnb = unbiased.count(r) ? 1 : 0;
    const Counts c = scalerSums(sc, {bMB, bPh});
    live14 = c.live[0], scaled14 = c.scaled[0], live23 = c.live[1], scaled23 = c.scaled[1];
    nMB = live23 > 0 ? live14 * scaled23 / live23 : 0;
    nGoodPh = hph->Integral(0, hph->GetNbinsX() + 1, 0, hph->GetNbinsY() + 1);
    nGoodPh10 = hph->Integral(0, hph->GetNbinsX() + 1, 1, 10);
    f10 = nGoodPh > 0 ? nGoodPh10 / nGoodPh : -1;
    storePh = scaled23 > 0 ? nGoodPh / scaled23 : -1;
    // high-pT photon-sample events (histmaker.C selection)
    nHi = 0;
    if (nMB > 0) {
      bool sbits[64];
      int mbd;
      float vz;
      std::vector<float> *pt = nullptr, *eta = nullptr, *npb = nullptr;
      st->SetBranchStatus("*", 0);
      for (auto b : {"ScaledTriggerVector", "cent_mb_decision", "mbd_vz", "cluster_pt", "cluster_eta", "cluster_npb"}) st->SetBranchStatus(b, 1);
      st->SetBranchAddress("ScaledTriggerVector", sbits);
      st->SetBranchAddress("cent_mb_decision", &mbd);
      st->SetBranchAddress("mbd_vz", &vz);
      st->SetBranchAddress("cluster_pt", &pt);
      st->SetBranchAddress("cluster_eta", &eta);
      st->SetBranchAddress("cluster_npb", &npb);
      for (Long64_t e = 0; e < st->GetEntries(); ++e) {
        st->GetEntry(e);
        if (!sbits[bPh] || mbd != 1 || !(fabs(vz) < 10)) continue;
        if (leadPt(pt, eta, npb) >= 15) ++nHi;
      }
      st->ResetBranchAddresses();
    }
    // unbiased runs: the stored MB (bit 14) sample from the exposure tree
    nGood14 = nGood14_10 = 0, epsRun = f10mbRun = -1;
    if (isUnb) {
      const TString v3 = Form("%s/%d/skim_%d.root", v3Dir.Data(), r, r);
      ROOT::RDataFrame d("exposure", v3.Data());
      auto g = d.Filter(Form("((trig_scaled >> %d) & 1ULL) == 1", bMB))
                .Filter("evt_record == 0 && cent_mb_decision == 1 && vtx_valid == 1")
                .Define("pct", "(cent_value >= 1) ? double(cent_value) - 1 : -0.5")
                .Define("az", "fabs(double(vtx_z))");
      auto h = g.Histo2D<double, double>({"hmb_run", "", 101, -1, 100, 60, 0, 60}, "pct", "az");
      nGood14 = h->Integral(0, 102, 0, 61);
      nGood14_10 = h->Integral(0, 102, 1, 10);
      hmb->Add(h.GetPtr());
      if (scaled14 > 0) { epsRun = nGood14 / scaled14; heps->Fill(epsRun); }
      if (nGood14 > 0) f10mbRun = nGood14_10 / nGood14;
      sumScaled14Unb += scaled14, sumGood14Unb += nGood14;
    }
    fo.cd();
    tr.Fill();
    ++nUsed;
    if (nMB > 0) {
      ++nPh;
      sumNMB += nMB;
      if (f10 < 0) ++nNoF10;
      nmbRun.push_back(nMB), f10Run.push_back(f10);
    }
    if (nUsed % 200 == 0) printf("make_norm: %d runs done (%.0f s)\n", nUsed, sw.RealTime()), sw.Continue();
  }
  if (sumScaled14Unb <= 0 || hmb->GetEntries() == 0) { printf("make_norm: no unbiased-run MB events\n"); return; }

  const double epsGood = sumGood14Unb / sumScaled14Unb;
  const double nmb10 = hmb->Integral(0, 102, 1, 10);
  const double f10mb = nmb10 / hmb->Integral(0, 102, 0, 61);
  // per-run F10 from the photon events; runs without photon events fall back to F10_mb
  for (size_t i = 0; i < nmbRun.size(); ++i) {
    const double fr = f10Run[i] >= 0 ? f10Run[i] : f10mb;
    sumNMBF10 += nmbRun[i] * fr;
    sumNMBF10_v += nmbRun[i] * f10mb;
  }
  const double f10ph = sumNMBF10 / sumNMB;

  // MB percentile distribution of the unbiased-run MB events (|v_z| < 10) and its upper end W: the MB selection covers
  // percentiles [0, W) of sigma_inel, W = 90 + 10 * (last decile / mean of deciles 4-9)
  TH1D * hcent = hmb->ProjectionX("hcent_mb", 1, 10);
  hcent->SetTitle("good MB events (bit 14), |v_{z}| < 10 cm, unbiased runs;centrality percentile;events");
  TH1D * hvz = hmb->ProjectionY("hvz_mb", 0, 102);
  hvz->SetTitle("good MB events (bit 14), unbiased runs;|v_{z}| (cm);events");
  double dec[10];
  for (int d = 0; d < 10; ++d) dec[d] = 100 * hcent->Integral(hcent->FindBin(10 * d + 0.5), hcent->FindBin(10 * d + 9.5)) / nmb10;
  double mid = 0;
  for (int d = 3; d < 9; ++d) mid += dec[d] / 6;
  const double W = 90 + 10 * std::min(1., dec[9] / mid);

  // N_evt per class:
  //   hNevt          nominal  Sum N_MB(run) F10(run) * width_c / (100 eps_trig)
//   hNevt_sel      Sum N_MB(run) F10(run) * eps_good * width_c / (100 eps_sel)   (selected-event count; cross-check)
  //   hNevt_F10mb    the same with the run-independent F10_mb
  //   hNevt_storedMB Sum N_MB(run) F10(run) * eps_good * w_c, the stored-MB-sample method: biased, the DST_JETCALO
  //                  filter (jet > 5 GeV or cluster > 7 GeV) drops low-activity MB events (kept for comparison)
  auto book = [&](const char * n, const char * t) {
    TH1D * h = new TH1D(n, t, centrality::nclass, 0, centrality::nclass);
    for (int k = 0; k < centrality::nclass; ++k) h->GetXaxis()->SetBinLabel(k + 1, centrality::label(k));
    return h;
  };
  TH1D * hw = book("hw", "P(class | good, |v_{z}| < 10 cm), stored MB events of the unbiased runs;;w_{c}");
  TH1D * hN = book("hNevt", Form("inelastic collisions, |v_{z}| < 10 cm: #varepsilon_{trig} = %.2f;;N_{evt}", epsTrig));
  TH1D * hNv = book("hNevt_F10mb", "as hNevt with the run-independent F10_mb;;N_{evt}");
  TH1D * hNg = book("hNevt_sel", Form("selected events, #varepsilon_{sel} = %.2f;;N_{evt}", epsSel));
  TH1D * hNs = book("hNevt_storedMB", "stored-MB-sample method (DST-filter biased);;N_{evt}");
  printf("\nmake_norm auau: %d runs used (%d with the photon trigger, %d of them without good photon events -> F10_mb), "
         "%d not readable, %d with unexpected trigger names\n", nUsed, nPh, nNoF10, nNoFile, nBadName);
  printf("  N_MB (live14 * scaled23/live23)  = %.6g\n", sumNMB);
  printf("  eps_trig = %.3f (sigma_inel fraction firing bit 14; input), eps_sel = %.3f (input), measured MB percentile range W = %.1f%%\n", epsTrig, epsSel, W);
  printf("  eps_good (stored, unbiased runs) = %.4f  (%.4g good bit-14 events / %.4g scaled; per-run mean %.4f, RMS %.4f)\n",
         epsGood, sumGood14Unb, sumScaled14Unb, heps->GetMean(), heps->GetRMS());
  printf("  F10: photon events %.4f (N_MB-weighted), MB events of the unbiased runs %.4f\n", f10ph, f10mb);
  for (int k = 0; k < centrality::nclass; ++k) {
    double nc = 0;
    for (int b = 1; b <= hcent->GetNbinsX(); ++b)
      if (centrality::inClass(k, hcent->GetBinLowEdge(b))) nc += hcent->GetBinContent(b);
    const double w = nc / nmb10, ew = sqrt(w * (1 - w) / nmb10);
    const double width = (centrality::hi[k] - centrality::lo[k]) / 100.;
    const double N = width / epsTrig * sumNMBF10, Nv = width / epsTrig * sumNMBF10_v, Ns = epsGood * w * sumNMBF10;
    const double Ng = epsGood * width / epsSel * sumNMBF10;
    hNg->SetBinContent(k + 1, Ng);
    hw->SetBinContent(k + 1, w), hw->SetBinError(k + 1, ew);
    hN->SetBinContent(k + 1, N), hNv->SetBinContent(k + 1, Nv);
    hNs->SetBinContent(k + 1, Ns), hNs->SetBinError(k + 1, Ns * sqrt(pow(ew / w, 2) + 1. / sumGood14Unb));
    printf("  %-7s N_evt = %.5g  (F10_mb: %.5g; selected-event count: %.5g, ratio %.3f; stored-MB method: %.5g, ratio %.2f)\n",
           centrality::label(k).Data(), N, Nv, Ng, Ng / N, Ns, Ns / N);
  }
  printf("  stored MB percentile deciles (%%):");
  for (int d = 0; d < 10; ++d) printf(" %.1f", dec[d]);
  printf("   invalid: %.2f\n", 100 * hcent->Integral(0, hcent->FindBin(-0.5)) / nmb10);
  // diagnostic: high-pT photon rate per MB-equivalent event vs. the photon trigger's stored fraction
  tr.SetBranchStatus("*", 1);
  double hiU = 0, nU = 0, hiB = 0, nB = 0;
  for (Long64_t i = 0; i < tr.GetEntries(); ++i) {
    tr.GetEntry(i);
    if (nMB <= 0) continue;
    const double den = nMB * epsGood * (f10 >= 0 ? f10 : f10mb);
    if (isUnb) hiU += nHi, nU += den; else hiB += nHi, nB += den;
  }
  printf("  photon sample events with cluster pT >= 15 GeV per MB-equivalent event: unbiased runs %.4g (%g events), "
         "other runs %.4g (%g events), ratio other/unbiased %.3f\n", nU > 0 ? hiU / nU : 0., hiU, nB > 0 ? hiB / nB : 0., hiB,
         (nU > 0 && hiU > 0 && nB > 0) ? (hiB / nB) / (hiU / nU) : 0.);
  tr.Draw("n_hi/(N_MB*F10):store_ph>>hdiag(50,0,1.2,60,0,0)", "N_MB>0 && F10>0 && n_hi>0", "goff");
  if (auto * hd = (TH2 *)gDirectory->Get("hdiag")) {
    hd->SetName("hrate_vs_store");
    hd->SetTitle("per run;stored fraction of the photon trigger (good events / scaled_{23});n_{hi} / (N_{MB} F10)");
  }
  fo.cd();
  tr.Write();
  hmb->Write();
  hcent->Write();
  hvz->Write();
  heps->Write();
  hw->Write();
  hN->Write();
  hNv->Write();
  if (auto * hd = gDirectory->Get("hrate_vs_store")) hd->Write();
  hNs->Write();
  TParameter<double>("eps_trig", epsTrig).Write();
  TParameter<double>("eps_sel", epsSel).Write();
  TParameter<double>("W_percent", W).Write();
  TParameter<double>("eps_good", epsGood).Write();
  TParameter<double>("F10_mb", f10mb).Write();
  TParameter<double>("F10_ph", f10ph).Write();
  TParameter<double>("N_MB_total", sumNMB).Write();
  TParameter<int>("n_runs_bad_names", nBadName).Write();
  TNamed("info", "N_evt(c) = Sum_runs live14*scaled23/live23 * F10(run) * width_c / (100 eps_trig); see make_norm.C").Write();
  fo.Close();
  printf("make_norm: wrote %s\n", outfile.Data());
}

// ========================================================================================================= p+p
void normPP(const TString & outfile, double sigmaMBD_mb, double fillFrac) {
  using namespace norm;
  const TString keepDir = kSkimTop + "/keep/skims/pp_data";
  const std::vector<int> runs = runsIn(keepDir);
  printf("make_norm pp: %zu runs in %s\n", runs.size(), keepDir.Data());
  const int bClk = 0, bMBD = 10, bPh = 30;  // histmaker.C (MBD, photon)
  TFile fo(outfile, "RECREATE");
  TTree tr("runs", "p+p per-run luminosity inputs");
  Int_t run, nameOk;
  Double_t clkRaw, mbdRaw, mbdLive, phLive, phScaled, p, fpu, L, Lspan, nCls, nCls10, nHi, nAll, nVtx;
  tr.Branch("run", &run);
  tr.Branch("name_ok", &nameOk);
  tr.Branch("clk_raw", &clkRaw);
  tr.Branch("mbd_raw", &mbdRaw);
  tr.Branch("mbd_live", &mbdLive);
  tr.Branch("ph_live", &phLive);
  tr.Branch("ph_scaled", &phScaled);
  tr.Branch("p_mbd", &p);
  tr.Branch("f_pileup", &fpu);
  tr.Branch("L_invmb", &L);            // all-z, per-file scaler sums
  tr.Branch("L_span_invmb", &Lspan);   // all-z, whole-run scaler spans (qa/pp_lumi.C)
  tr.Branch("n_cls", &nCls);           // photon-triggered events with an ABCD-classified cluster pT >= 10 GeV (npb > 0.5, |eta| < 1.1)
  tr.Branch("n_cls10", &nCls10);       // ... with |v_z| < 10
  tr.Branch("n_hi", &nHi);             // ... with |v_z| < 10 and the classified cluster pT >= 15 GeV
  tr.Branch("n_all", &nAll);           // diagnostic: photon-triggered events with any cluster pT >= 10 GeV
  tr.Branch("n_vtx", &nVtx);           // ... with a vertex
  double sumL = 0, sumLspan = 0, sumCls = 0, sumCls10 = 0, sumAll = 0, sumVtx = 0;
  int nBadName = 0, nNoFile = 0;
  std::vector<double> Lr, clsr, cls10r;
  for (int r : runs) {
    run = r;
    TFile f(Form("%s/%d/skim_%d.root", keepDir.Data(), r, r), "READ");
    auto * sc = f.IsZombie() ? nullptr : dynamic_cast<TTree *>(f.Get("scalers"));
    auto * st = f.IsZombie() ? nullptr : dynamic_cast<TTree *>(f.Get("skimTree"));
    if (!sc || !st) { printf("make_norm: run %d: missing scalers/skimTree, skipped\n", r); ++nNoFile; continue; }
    const auto names = triggerNames(f);
    nameOk = nameIs(names, bClk, {"Clock"}) && nameIs(names, bMBD, {"MBD N&S >= 1"}) && nameIs(names, bPh, {"Photon 4 GeV"});
    if (!nameOk) ++nBadName;
    const Counts c = scalerSums(sc, {bClk, bMBD, bPh});
    auto lumi = [&](double clk, double mraw, double mlive, double plive, double pscaled, double & pp, double & fp) {
      pp = clk > 0 ? mraw / (clk * fillFrac) : 0;
      fp = (pp > 0 && pp < 1) ? -std::log(1 - pp) / pp : 1;
      return plive > 0 ? mlive * fp * pscaled / plive / sigmaMBD_mb : 0.;
    };
    clkRaw = c.raw[0], mbdRaw = c.raw[1], mbdLive = c.live[1], phLive = c.live[2], phScaled = c.scaled[2];
    L = lumi(clkRaw, mbdRaw, mbdLive, phLive, phScaled, p, fpu);
    double ps, fs;
    Lspan = lumi(c.rawSpan[0], c.rawSpan[1], c.liveSpan[1], c.liveSpan[2], c.scaledSpan[2], ps, fs);
    const double kZcutPP = 60.;  // p+p analysis |v_z| window (histmaker.C zcut); every p+p vertex is within it
    nCls = nCls10 = nHi = nAll = nVtx = 0;
    if (L > 0) {
      bool sbits[64];
      float vz;
      std::vector<float> *pt = nullptr, *eta = nullptr, *npb = nullptr;
      std::vector<int> *iabcd = nullptr;
      st->SetBranchStatus("*", 0);
      for (auto b : {"ScaledTriggerVector", "mbd_vz", "cluster_pt", "cluster_eta", "cluster_npb", "cluster_iabcd"}) st->SetBranchStatus(b, 1);
      st->SetBranchAddress("ScaledTriggerVector", sbits);
      st->SetBranchAddress("mbd_vz", &vz);
      st->SetBranchAddress("cluster_pt", &pt);
      st->SetBranchAddress("cluster_eta", &eta);
      st->SetBranchAddress("cluster_npb", &npb);
      st->SetBranchAddress("cluster_iabcd", &iabcd);
      for (Long64_t e = 0; e < st->GetEntries(); ++e) {
        st->GetEntry(e);
        if (!sbits[bPh]) continue;
        if (leadPt(pt, eta, npb) >= 10) { ++nAll; if (std::isfinite(vz)) ++nVtx; }
        float lc = 0;  // leading ABCD-classified cluster
        for (size_t i = 0; i < pt->size(); i++)
          if (iabcd->at(i) != -1 && npb->at(i) >= 0.5 && fabs(eta->at(i)) <= 1.1 && pt->at(i) > lc) lc = pt->at(i);
        if (lc < 10) continue;
        ++nCls;
        if (fabs(vz) < kZcutPP) { ++nCls10; if (lc >= 15) ++nHi; }
      }
      st->ResetBranchAddresses();
    }
    fo.cd();
    tr.Fill();
    if (L > 0) {
      sumL += L, sumLspan += Lspan, sumCls += nCls, sumCls10 += nCls10, sumAll += nAll, sumVtx += nVtx;
      Lr.push_back(L), clsr.push_back(nCls), cls10r.push_back(nCls10);
    }
  }
  const double fzG = sumCls > 0 ? sumCls10 / sumCls : 0;
  double Leff = 0;
  int nFallback = 0;
  for (size_t i = 0; i < Lr.size(); ++i) {
    if (clsr[i] >= 50) Leff += Lr[i] * cls10r[i] / clsr[i];
    else Leff += Lr[i] * fzG, ++nFallback;
  }
  const double epsAny = sumAll > 0 ? sumVtx / sumAll : 0;
  printf("\nmake_norm pp: %lld runs read (%zu with the photon trigger), %d not readable, %d with unexpected trigger names\n",
         tr.GetEntries(), Lr.size(), nNoFile, nBadName);
  printf("  L_full (all z, per-file scaler sums) = %.3f pb^-1   (whole-run spans %.3f pb^-1; PPG12: 64.37 pb^-1)\n",
         sumL * 1e-9, sumLspan * 1e-9);
  printf("  f_z = P(|v_z| < 60 | vertex) of ABCD-classified photon events = %.4f (%.0f of %.0f events)\n", fzG, sumCls10, sumCls);
  printf("  L_eff = Sum L(run) f_z(run) = %.3f pb^-1   (global f_z: %.3f pb^-1; %d runs used the global value)\n",
         Leff * 1e-9, sumL * fzG * 1e-9, nFallback);
  printf("  not applied: vertex-finding efficiency of photon events (from simulation, efficiency step); the data value for\n"
         "  any cluster >= 10 GeV, %.4f, is dominated by non-collision clusters (classified clusters always have a vertex)\n", epsAny);
  fo.cd();
  tr.Write();
  TParameter<double>("L_full_invmb", sumL).Write();
  TParameter<double>("L_full_span_invmb", sumLspan).Write();
  TParameter<double>("L_eff_invmb", Leff).Write();
  TParameter<double>("L_eff_global_invmb", sumL * fzG).Write();
  TParameter<double>("f_z", fzG).Write();
  TParameter<double>("eps_vtx_anycluster", epsAny).Write();
  TParameter<double>("sigma_MBD_mb", sigmaMBD_mb).Write();
  TParameter<double>("fill_frac", fillFrac).Write();
  TParameter<int>("n_runs_bad_names", nBadName).Write();
  TNamed("info", "L_eff = Sum_runs live_MBD*f_pileup*scaled30/live30/sigma_MBD * f_z(run); vertex-finding efficiency not included; see make_norm.C").Write();
  fo.Close();
  printf("make_norm: wrote %s\n", outfile.Data());
}

void make_norm(const char * speciesArg = "auau", double sigmaMBD_mb = 25.2, double fillFrac = 111. / 120., double epsTrig = 0.70, double epsSel = 0.90) {
  const TString species = speciesArg;
  const TString histdir = TString(gSystem->DirName(gSystem->DirName(gSystem->GetFromPipe("readlink -f " + TString(__FILE__))))) + "/hists";
  const TString outfile = histdir + "/norm_" + species + ".root";
  if (species == "auau") normAuAu(outfile, epsTrig, epsSel);
  else if (species == "pp") normPP(outfile, sigmaMBD_mb, fillFrac);
  else printf("make_norm: species must be auau or pp\n");
}
