// trigeff_abcd.C: photon-trigger efficiency per ABCD region (calculation; drawing/draw_trigeff_abcd.C draws it).
// Efficiency as PPG12 Eq. 2, counted PER CLUSTER (the way the yields are counted):
//   eps_r(pT) = N(clusters in region r, event scaled[ref] && live[photon]) / N(clusters in region r, event scaled[ref])
// Clusters as histmaker.C: NPB > 0.5, |eta| < 1.1, cluster_iabcd == r (r = 0..3 for A..D); "any" = any region.
// Events as histmaker.C: Au+Au: cent_mb_decision == 1, |vz| < 10 cm, excluded runs dropped, per centrality class;
//   p+p: |vz| < 60 cm. Only runs in which the photon trigger is active (>= 1 event with scaled[photon]).
//   p+p   reference 10 "MBD N&S >= 1",           photon 30 "Photon 4 GeV"
//   Au+Au reference 14 "MBD N&S >= 2, vtx < 150", photon 23 "Photon 12 GeV + MBD NS >= 2, vtx < 150 cm"
// Also the leading-cluster (|eta| < 1.1, any cluster) definition of histmaker.C's htrigeffnum/den, for comparison.
// Output: hists/trigeff_abcd_<species>.root:
//   hnum_<R>[_c<k>], hden_<R>[_c<k>]  (R = A, B, C, D, any, lead; 1-GeV bins 10-40)
//   eff_<R>[_c<k>]                    TGraphAsymmErrors (Clopper-Pearson 68%) in the analysis bins 10-32
//   plateau_<R>[_c<k>]                TH1D 1 bin: N(fired)/N(ref) for pT in [plo, 32) GeV, binomial error
// Usage: root -b -q 'trigeff_abcd.C("auau")'   (or "pp")
//        reqActive = false keeps runs without the photon trigger (diagnostic; write with outTag, e.g. "_allruns")
#include "centrality.h"

void trigeff_abcd(const char * speciesArg = "auau", double plo = -1, bool reqActive = true, const char * outTag = "") {
  const TString species = speciesArg;
  const bool isAuAu = species == "auau";
  if (!isAuAu && species != "pp") { printf("trigeff_abcd: species must be auau or pp\n"); return; }
  if (plo < 0) plo = isAuAu ? 15 : 10;
  const TString macrodir = gSystem->DirName(gSystem->GetFromPipe("readlink -f " + TString(__FILE__)));
  const TString histdir = TString(gSystem->DirName(macrodir)) + "/hists";
  const TString in = "/sphenix/tg/tg01/jets/samfred/photon_raa/keep/hadded/" + species + "_data.root";
  const int refBit = isAuAu ? 14 : 10, phoBit = isAuAu ? 23 : 30;
  const double zcut = isAuAu ? 10. : 60.;
  TFile f(in);
  TTree * t = (TTree *)f.Get("skimTree");
  if (!t) { printf("trigeff_abcd: no skimTree in %s\n", in.Data()); return; }
  std::set<int> excluded;
  if (isAuAu) excluded = centrality::readRuns(macrodir + "/runlists/excluded_runs_auau.txt");

  int run = 0, mbDec = 1;
  bool sc[64] = {0}, lv[64] = {0};
  float vz = 0, cent = 0;
  std::vector<float> * pt = nullptr, * eta = nullptr, * npb = nullptr;
  std::vector<int> * iabcd = nullptr;
  t->SetBranchStatus("*", 0);
  for (auto b : {"RunNumber", "ScaledTriggerVector", "LiveTriggerVector", "mbd_vz", "cluster_pt", "cluster_eta", "cluster_npb", "cluster_iabcd"})
    t->SetBranchStatus(b, 1);
  t->SetBranchAddress("RunNumber", &run), t->SetBranchAddress("ScaledTriggerVector", sc), t->SetBranchAddress("LiveTriggerVector", lv);
  t->SetBranchAddress("mbd_vz", &vz), t->SetBranchAddress("cluster_pt", &pt), t->SetBranchAddress("cluster_eta", &eta);
  t->SetBranchAddress("cluster_npb", &npb), t->SetBranchAddress("cluster_iabcd", &iabcd);
  if (isAuAu) {
    t->SetBranchStatus("mbd_centrality", 1), t->SetBranchStatus("cent_mb_decision", 1);
    t->SetBranchAddress("mbd_centrality", &cent), t->SetBranchAddress("cent_mb_decision", &mbDec);
  }

  // pass 1: runs with the photon trigger active
  std::set<int> active;
  {
    TTree * t1 = t;
    for (Long64_t i = 0; i < t1->GetEntries(); i++) {
      t1->GetBranch("RunNumber")->GetEntry(i);
      if (active.count(run)) continue;
      t1->GetBranch("ScaledTriggerVector")->GetEntry(i);
      if (sc[phoBit]) active.insert(run);
    }
  }
  printf("trigeff_abcd(%s): %zu runs with scaled bit %d\n", species.Data(), active.size(), phoBit);

  const int nR = 6;
  const char * rn[nR] = {"A", "B", "C", "D", "any", "lead"};
  const int ncl = isAuAu ? centrality::nclass : 0, nset = 1 + ncl;
  std::vector<std::vector<TH1D *>> hn(nset, std::vector<TH1D *>(nR)), hd(nset, std::vector<TH1D *>(nR));
  gSystem->mkdir(histdir, true);
  TFile fo(histdir + "/trigeff_abcd_" + species + outTag + ".root", "RECREATE");
  for (int s = 0; s < nset; s++)
    for (int r = 0; r < nR; r++) {
      const TString sfx = s == 0 ? TString("") : centrality::suffix(s - 1);
      hn[s][r] = new TH1D(Form("hnum_%s", rn[r]) + sfx, Form("region %s, ref && live photon;cluster #it{p}_{T} [GeV];clusters", rn[r]), 30, 10, 40);
      hd[s][r] = new TH1D(Form("hden_%s", rn[r]) + sfx, Form("region %s, ref;cluster #it{p}_{T} [GeV];clusters", rn[r]), 30, 10, 40);
    }

  Long64_t nRef = 0;
  for (Long64_t i = 0; i < t->GetEntries(); i++) {
    t->GetEntry(i);
    if (!sc[refBit] || (reqActive && !active.count(run))) continue;
    if (isAuAu && (excluded.count(run) || mbDec != 1)) continue;
    if (!(fabs(vz) < zcut)) continue;
    ++nRef;
    const bool fired = lv[phoBit];
    const double pct = isAuAu ? centrality::percentile(cent) : -1;
    std::vector<int> sets = {0};
    for (int k = 0; k < ncl; k++) if (centrality::inClass(k, pct)) sets.push_back(1 + k);
    float lead = 0;
    for (size_t k = 0; k < pt->size(); k++) {
      if (fabs(eta->at(k)) < 1.1 && pt->at(k) > lead) lead = pt->at(k);
      if (!(npb->at(k) >= 0.5) || fabs(eta->at(k)) > 1.1) continue;
      const int r = iabcd->at(k);
      if (r < 0 || r > 3) continue;
      for (int s : sets)
        for (int rr : {r, 4}) { hd[s][rr]->Fill(pt->at(k)); if (fired) hn[s][rr]->Fill(pt->at(k)); }
    }
    for (int s : sets) { hd[s][5]->Fill(lead); if (fired) hn[s][5]->Fill(lead); }
  }
  printf("trigeff_abcd(%s): %lld reference events in the analysis selection\n", species.Data(), nRef);

  const double ed[] = {10, 12, 14, 16, 18, 20, 22, 24, 26, 28, 32};
  const int nb = 10;
  fo.cd();
  for (int s = 0; s < nset; s++) {
    const TString sfx = s == 0 ? TString("") : centrality::suffix(s - 1);
    printf("%s\n  region  plateau(>=%g)          per analysis bin (eff [N_ref])\n", s == 0 ? (isAuAu ? "all centralities" : "p+p") : centrality::label(s - 1).Data(), plo);
    for (int r = 0; r < nR; r++) {
      TH1 * N = hn[s][r]->Rebin(nb, Form("num_tmp_%d_%d", s, r), ed), * D = hd[s][r]->Rebin(nb, Form("den_tmp_%d_%d", s, r), ed);
      TGraphAsymmErrors * g = new TGraphAsymmErrors();
      g->SetName(Form("eff_%s", rn[r]) + sfx);
      TString line;
      for (int b = 1; b <= nb; b++) {
        const double n = N->GetBinContent(b), d = D->GetBinContent(b);
        if (d <= 0) continue;
        const double e = n / d, lo = TEfficiency::ClopperPearson(d, n, 0.683, false), hi = TEfficiency::ClopperPearson(d, n, 0.683, true);
        const int j = g->GetN();
        g->SetPoint(j, D->GetBinCenter(b), e), g->SetPointError(j, 0, 0, e - lo, hi - e);
        line += Form(" %.0f:%.3f[%.0f]", ed[b - 1], e, d);
      }
      const int b0 = hn[s][r]->FindBin(plo + 1e-6), b1 = hn[s][r]->FindBin(32 - 1e-6);
      const double pn = hn[s][r]->Integral(b0, b1), pd = hd[s][r]->Integral(b0, b1), pe = pd > 0 ? pn / pd : 0;
      TH1D * hp = new TH1D(Form("plateau_%s", rn[r]) + sfx, Form("plateau, pT in [%g, 32)", plo), 1, 0, 1);
      hp->SetBinContent(1, pe), hp->SetBinError(1, pd > 0 ? sqrt(pe * (1 - pe) / pd) : 0);
      printf("  %-5s  %.4f +- %.4f [%6.0f] %s\n", rn[r], pe, hp->GetBinError(1), pd, line.Data());
      g->Write(), hp->Write();
      delete N, delete D;
    }
  }
  for (int s = 0; s < nset; s++) for (int r = 0; r < nR; r++) hn[s][r]->Write(), hd[s][r]->Write();
  TNamed("info", Form("per-cluster photon trigger efficiency per ABCD region; ref bit %d, photon bit %d, |vz| < %g", refBit, phoBit, zcut)).Write();
  fo.Close();
  printf("trigeff_abcd: wrote %s/trigeff_abcd_%s%s.root\n", histdir.Data(), species.Data(), outTag);
}
