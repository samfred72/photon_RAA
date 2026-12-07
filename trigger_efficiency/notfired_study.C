// notfired_study.C: calculation. Where do the Photon 12 inefficiencies at 15-20 GeV come from?
// Sample: hadded Au+Au data skim, MB scaled (bit 14) events with |vz| < 10 cm, in runs where Photon 12 is used
// (trigeff runinfo photon12_used == 1, bit 23). Leading cluster (|eta| < 0.7, as trigeff lead_et) with
// 15 <= ET < 20 GeV. "fired" = live bit 23 set.
// Output: output/notfired_study.root with fired / notfired distributions of the leading cluster:
//   h_<var>_<fired|notfired>: npb, iso, bdt, eta, phi, cent, mbd_t0, vz, nclus (clusters ET>12 in the event),
//   second-cluster ET; per-run counts h_run_<fired|notfired>; eta-phi maps.
// It also prints a breakdown of the not-fired events: runs with zero efficiency ("dead"), low NPB score, etc.
// Usage: root -b -q notfired_study.C
void notfired_study() {
  const TString dir = TString(gSystem->DirName(gSystem->GetFromPipe("readlink -f " + TString(__FILE__)))) + "/output";
  // runs where Photon 12 is used
  std::set<int> used;
  {
    TFile f(dir + "/trigeff_auau_merged.root");
    auto *t = (TTree *)f.Get("runinfo");
    int run = 0, u = 0, st = 0;
    t->SetBranchAddress("run", &run); t->SetBranchAddress("photon12_used", &u); t->SetBranchAddress("status", &st);
    for (Long64_t i = 0; i < t->GetEntries(); i++) { t->GetEntry(i); if (u == 1 && st == 0) used.insert(run); }
  }
  printf("notfired_study: %zu runs with Photon 12 used\n", used.size());

  ROOT::EnableImplicitMT(8);
  ROOT::RDataFrame d("skimTree", "/sphenix/tg/tg01/jets/samfred/photon_raa/keep/hadded/auau_data.root");
  auto isUsed = [used](int r) { return used.count(r) > 0; };
  auto df = d.Filter(isUsed, {"RunNumber"})
              .Filter("ScaledTriggerVector[14] && std::isfinite(mbd_vz) && abs(mbd_vz) < 10")
              .Define("acc", "abs(cluster_eta) < 0.7")
              .Define("ilead", "acc.size() ? (int)ROOT::VecOps::ArgMax(cluster_pt * acc) : -1")
              .Filter("ilead >= 0 && acc[ilead]")
              .Define("lead_et", "cluster_pt[ilead]")
              .Filter("lead_et >= 15 && lead_et < 20")
              .Define("fired", "(bool)LiveTriggerVector[23]")
              .Define("npb", "cluster_npb[ilead]").Define("iso", "cluster_iso[ilead]").Define("bdt", "cluster_bdt[ilead]")
              .Define("eta", "cluster_eta[ilead]").Define("phi", "cluster_phi[ilead]")
              .Define("cent", "mbd_centrality >= 1 ? mbd_centrality - 1 : -5.f")
              .Define("nclus", "(int)Sum(cluster_pt > 12)")
              .Define("second", "nclus > 1 ? ROOT::VecOps::Sort(cluster_pt)[cluster_pt.size() - 2] : 0.f")
              .Define("runD", "double(RunNumber)");
  auto dfF = df.Filter("fired"), dfN = df.Filter("!fired");
  struct H { const char *v; int n; double lo, hi; };
  const std::vector<H> hs = {{"npb", 60, -1.1, 1.1}, {"iso", 60, -10, 30}, {"bdt", 50, 0, 1}, {"eta", 56, -0.7, 0.7},
                             {"phi", 64, -M_PI, M_PI}, {"cent", 22, -10, 100}, {"mbd_t0", 80, -20, 20}, {"mbd_vz", 40, -10, 10},
                             {"nclus", 10, 0, 10}, {"second", 40, 0, 40}};
  std::vector<ROOT::RDF::RResultPtr<TH1D>> out;
  for (auto &h : hs) {
    out.push_back(dfF.Histo1D({Form("h_%s_fired", h.v), Form("%s, Photon 12 fired", h.v), h.n, h.lo, h.hi}, h.v));
    out.push_back(dfN.Histo1D({Form("h_%s_notfired", h.v), Form("%s, Photon 12 not fired", h.v), h.n, h.lo, h.hi}, h.v));
  }
  auto rF = dfF.Histo1D({"h_run_fired", ";run;events", 11500, 67500, 79000}, "runD");
  auto rN = dfN.Histo1D({"h_run_notfired", ";run;events", 11500, 67500, 79000}, "runD");
  auto mF = dfF.Histo2D({"h_etaphi_fired", ";#eta;#phi", 96, -1.1, 1.1, 256, -M_PI, M_PI}, "eta", "phi");
  auto mN = dfN.Histo2D({"h_etaphi_notfired", ";#eta;#phi", 96, -1.1, 1.1, 256, -M_PI, M_PI}, "eta", "phi");

  TFile fo(dir + "/notfired_study.root", "RECREATE");
  for (auto &h : out) h->Write();
  rF->Write(); rN->Write(); mF->Write(); mN->Write();

  // ---- breakdown of the not-fired events ----
  const double nF = rF->GetEntries(), nN = rN->GetEntries();
  printf("\nleading cluster 15-20 GeV, MB scaled, |vz|<10: fired %.0f, not fired %.0f, efficiency %.4f\n", nF, nN, nF / (nF + nN));
  // (a) dead runs: no fired event in the run although it has >= 5 events
  std::set<int> dead;
  for (int b = 1; b <= rF->GetNbinsX(); b++) {
    const double f = rF->GetBinContent(b), n = rN->GetBinContent(b);
    if (f == 0 && n >= 5) dead.insert((int)rF->GetBinLowEdge(b));
  }
  double nDead = 0, fDead = 0;
  for (int r : dead) { nDead += rN->GetBinContent(rN->FindBin(r + 0.5)); fDead += rF->GetBinContent(rF->FindBin(r + 0.5)); }
  printf("(a) runs with 0 fired and >= 5 events: %zu runs, %.0f not-fired events (%.1f%% of all not-fired)\n", dead.size(), nDead, 100 * nDead / nN);
  printf("    efficiency without those runs: %.4f\n", nF / (nF + nN - nDead));
  // (b) by NPB score (outside dead runs, approximate: histogram over all)
  auto *hnF = (TH1 *)out[0].GetPtr(), *hnN = (TH1 *)out[1].GetPtr();
  const int b05 = hnF->FindBin(0.5 + 1e-6);
  const double fLow = hnF->Integral(0, b05 - 1), nLow = hnN->Integral(0, b05 - 1);
  printf("(b) NPB score <= 0.5: fired %.0f, not fired %.0f (%.1f%% of not-fired); efficiency NPB > 0.5: %.4f, NPB <= 0.5: %.4f\n",
         fLow, nLow, 100 * nLow / nN, (nF - fLow) / (nF - fLow + nN - nLow), fLow / (fLow + nLow));
  // (c) MBD t0 and centrality: means
  for (int i = 0; i < (int)hs.size(); i++)
    printf("    %-7s fired mean %+7.3f rms %6.3f | not fired mean %+7.3f rms %6.3f\n", hs[i].v, out[2 * i]->GetMean(), out[2 * i]->GetRMS(),
           out[2 * i + 1]->GetMean(), out[2 * i + 1]->GetRMS());
  // (d) the combined efficiency outside dead runs and with NPB > 0.5
  auto cleanF = dfF.Filter([dead](int r) { return dead.count(r) == 0; }, {"RunNumber"}).Filter("npb > 0.5").Count();
  auto cleanN = dfN.Filter([dead](int r) { return dead.count(r) == 0; }, {"RunNumber"}).Filter("npb > 0.5").Count();
  printf("(d) without dead runs AND NPB > 0.5: fired %llu, not fired %llu, efficiency %.4f\n", *cleanF, *cleanN, double(*cleanF) / (*cleanF + *cleanN));
  TString deadList;
  for (int r : dead) deadList += Form("%d ", r);
  TNamed("dead_runs", deadList.Data()).Write();
  fo.Close();
  printf("notfired_study: wrote %s/notfired_study.root\n", dir.Data());
}
