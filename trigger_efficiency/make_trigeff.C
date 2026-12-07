// make_trigeff.C: efficiencies from the merged trigeff.C histograms (calculation step; plotting is separate).
// Usage: root -b -q make_trigeff.C      (after merge.sh)
// Input:  output/trigeff_auau_merged.root
// Output: output/trigeff_auau.root, TGraphAsymmErrors eff_<trigger>_<variable>_<selection>_<centrality>
//         with Clopper-Pearson 68% intervals (TEfficiency), plus the 1D numerator/denominator projections
//         (50 bins of 1 GeV from 0 to 50), and the eta-phi maps etaphi_<trigger>_{fired,notfired}_{vz60,vz10}.
//   trigger: photon10, photon12;  variable: lead_et, max_e;  selection: all, vz60, vz10;
//   centrality: c0_100 (all valid), c0_10, c10_30, c30_50, c50_80, c80_100, c10_20, c20_40, c40_80.
// Prints the efficiency in the analysis bins of leading ET (12-14, ..., 28-32 GeV) for vz10 and vz60, all centralities.

void make_trigeff() {
  const TString dir = TString(gSystem->DirName(gSystem->GetFromPipe("readlink -f " + TString(__FILE__)))) + "/output";
  TFile *fin = TFile::Open(dir + "/trigeff_auau_merged.root");
  if (!fin || fin->IsZombie()) { printf("make_trigeff: no %s/trigeff_auau_merged.root (run merge.sh)\n", dir.Data()); return; }
  TFile *fout = TFile::Open(dir + "/trigeff_auau.root", "RECREATE");
  const char *tags[2] = {"photon10", "photon12"}, *vars[2] = {"lead_et", "max_e"}, *evs[3] = {"all", "vz60", "vz10"};
  struct C { const char *n; double lo, hi; };
  const std::vector<C> cents = {{"c0_100", 0, 100}, {"c0_10", 0, 10}, {"c10_30", 10, 30}, {"c30_50", 30, 50}, {"c50_80", 50, 80}, {"c80_100", 80, 100},
                                {"c10_20", 10, 20}, {"c20_40", 20, 40}, {"c40_80", 40, 80}};  // current analysis classes (centrality.h)
  for (int k = 0; k < 2; k++) for (int v = 0; v < 2; v++) for (int s = 0; s < 3; s++) {
    auto *hd = (TH2D *)fin->Get(Form("den_%s_%s_%s", tags[k], vars[v], evs[s]));
    auto *hn = (TH2D *)fin->Get(Form("num_%s_%s_%s", tags[k], vars[v], evs[s]));
    if (!hd || !hn) { printf("make_trigeff: missing %s %s %s\n", tags[k], vars[v], evs[s]); continue; }
    for (auto &c : cents) {
      const int b0 = hd->GetYaxis()->FindBin(c.lo + 1e-6), b1 = hd->GetYaxis()->FindBin(c.hi - 1e-6);
      const TString nm = Form("%s_%s_%s_%s", tags[k], vars[v], evs[s], c.n);
      TH1D *d = hd->ProjectionX("den_" + nm, b0, b1), *n = hn->ProjectionX("num_" + nm, b0, b1);
      d->Rebin(d->GetNbinsX() / 50); n->Rebin(n->GetNbinsX() / 50);  // 50 bins of 1 GeV, 0-50
      fout->cd(); d->Write(); n->Write();
      if (!TEfficiency::CheckConsistency(*n, *d)) { printf("make_trigeff: inconsistent %s\n", nm.Data()); continue; }
      TEfficiency e(*n, *d);
      e.SetStatisticOption(TEfficiency::kFCP); e.SetConfidenceLevel(0.682689);
      TGraphAsymmErrors *g = e.CreateGraph();
      g->SetName("eff_" + nm);
      g->SetTitle(Form("%s / MB;%s;efficiency", tags[k], hd->GetXaxis()->GetTitle()));
      g->Write();
    }
  }
  // eta-phi maps of clusters with ET > 15 GeV (scaled MB, |vz| < 60 and < 10), trigger fired / not fired: copied for drawing
  for (int k = 0; k < 2; k++) for (const char *fs : {"fired", "notfired"}) for (const char *ms : {"vz60", "vz10"}) {
    if (auto *h = (TH2 *)fin->Get(Form("etaphi_%s_%s_%s", tags[k], fs, ms))) { fout->cd(); h->Write(); }
    else printf("make_trigeff: no etaphi_%s_%s_%s (per-run files predate these maps)\n", tags[k], fs, ms);
  }
  // summary: analysis bins, leading ET, |vz| < 10 and < 60, all centralities
  const double bins[9] = {12, 14, 16, 18, 20, 22, 24, 28, 32};
  for (const char *vsel : {"vz10", "vz60"}) for (int k = 0; k < 2; k++) {
    auto *hd = (TH1D *)fout->Get(Form("den_%s_lead_et_%s_c0_100", tags[k], vsel));
    auto *hn = (TH1D *)fout->Get(Form("num_%s_lead_et_%s_c0_100", tags[k], vsel));
    if (!hd || !hn) continue;
    TH1D *d = (TH1D *)hd->Rebin(8, Form("dsum%d%s", k, vsel), bins), *n = (TH1D *)hn->Rebin(8, Form("nsum%d%s", k, vsel), bins);
    TEfficiency e(*n, *d); e.SetStatisticOption(TEfficiency::kFCP); e.SetConfidenceLevel(0.682689);
    printf("%s (leading ET, |vz|<%s, 0-100%%):\n", tags[k], vsel + 2);
    for (int b = 1; b <= 8; b++)
      printf("  %4.0f-%4.0f GeV: %.4f -%.4f/+%.4f   (%0.f / %0.f)\n", bins[b - 1], bins[b], e.GetEfficiency(b),
             e.GetEfficiencyErrorLow(b), e.GetEfficiencyErrorUp(b), n->GetBinContent(b), d->GetBinContent(b));
  }
  // run bookkeeping
  if (auto *t = (TTree *)fin->Get("runinfo"))
    printf("runs: %lld merged; photon10 used in %lld, photon12 used in %lld; no/disabled MB reference in %lld\n", t->GetEntries(),
           t->GetEntries("photon10_used"), t->GetEntries("photon12_used"), t->GetEntries("status!=0"));
  fout->Close();
  printf("make_trigeff: wrote %s/trigeff_auau.root\n", dir.Data());
}
