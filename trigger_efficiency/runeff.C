// runeff.C: calculation. Run-by-run quantities for the Au+Au photon trigger:
//  (1) Photon 12 (and Photon 10) trigger efficiency per run, integrated over 15 <= x < 20 GeV, |vz| < 10 cm, all
//      centralities, from the per-run trigeff outputs listed in output/merge_inputs.txt (the merged run list).
//      x = leading photon-cluster ET (lead_et) and highest EMCal cluster E (max_e).
//      Graphs eff_<trigger>_<var>_run (x = run number, Clopper-Pearson 68%) and den_<trigger>_<var>_run (denominator
//      per run); TVectorD sum_<trigger>_<var> = {summed numerator, summed denominator}. Runs with an empty denominator
//      (trigger not used) are skipped.
//  (2) Hot-tower occupancy per run from the hadded Au+Au data skim (clusters ET >= 12 GeV, |eta| < 0.7):
//      tower1: phi row 1.362, -0.71 < eta < -0.53, 31 < E < 34.5 GeV (only visible for vz ~ -60..-40 cm)
//      tower2: phi row -0.160, |eta| < 0.25, 34.5 < E < 37 GeV
//      control: all clusters with E > 15 GeV
//      Histograms h_<name>_run (counts per run, x = run number, 1 bin per run) and the skim events per run.
// Output: output/runeff.root.   Usage: root -b -q runeff.C     then: root -b -q draw_runeff.C

void runeff() {
  const TString dir = TString(gSystem->DirName(gSystem->GetFromPipe("readlink -f " + TString(__FILE__)))) + "/output";
  const int r0 = 67500, r1 = 79000;
  TFile *fout = TFile::Open(dir + "/runeff.root", "RECREATE");

  // (1) per-run efficiency
  const char *tags[2] = {"photon10", "photon12"}, *vars[2] = {"lead_et", "max_e"};
  std::vector<double> X[2][2], Y[2][2], EL[2][2], EH[2][2], D[2][2];
  double sumN[2][2] = {}, sumD[2][2] = {};
  std::ifstream in((dir + "/merge_inputs.txt").Data());
  std::string fn;
  int nfile = 0;
  while (in >> fn) {
    TFile *f = TFile::Open(fn.c_str());
    if (!f || f->IsZombie()) { printf("runeff: cannot open %s\n", fn.c_str()); continue; }
    const int run = std::stoi(gSystem->BaseName(fn.c_str()));
    nfile++;
    for (int k = 0; k < 2; k++) for (int v = 0; v < 2; v++) {
      auto *hd = (TH2 *)f->Get(Form("den_%s_%s_vz10", tags[k], vars[v]));
      auto *hn = (TH2 *)f->Get(Form("num_%s_%s_vz10", tags[k], vars[v]));
      if (!hd || !hn) continue;
      const int b0 = hd->GetXaxis()->FindBin(15 + 1e-6), b1 = hd->GetXaxis()->FindBin(20 - 1e-6);
      const int y1 = hd->GetNbinsY() + 1;  // all centralities incl. invalid, as the c0_100 curves use valid only:
      const int yv = hd->GetYaxis()->FindBin(0 + 1e-6);  // valid centrality starts at 0
      const double d = hd->Integral(b0, b1, yv, y1), n = hn->Integral(b0, b1, yv, y1);
      if (d <= 0) continue;
      const double e = n / d;
      X[k][v].push_back(run); Y[k][v].push_back(e); D[k][v].push_back(d);
      sumN[k][v] += n; sumD[k][v] += d;
      EL[k][v].push_back(e - TEfficiency::ClopperPearson(d, n, 0.682689, false));
      EH[k][v].push_back(TEfficiency::ClopperPearson(d, n, 0.682689, true) - e);
    }
    f->Close();
  }
  fout->cd();
  for (int k = 0; k < 2; k++) for (int v = 0; v < 2; v++) {
    const int n = X[k][v].size();
    std::vector<double> zero(n, 0);
    auto *g = new TGraphAsymmErrors(n, X[k][v].data(), Y[k][v].data(), zero.data(), zero.data(), EL[k][v].data(), EH[k][v].data());
    g->SetName(Form("eff_%s_%s_run", tags[k], vars[v]));
    g->SetTitle(Form("%s, %s 15-20 GeV, |v_{z}| < 10 cm;run;efficiency", tags[k], vars[v]));
    g->Write();
    TGraph gd(n, X[k][v].data(), D[k][v].data());  // denominator per run
    gd.SetName(Form("den_%s_%s_run", tags[k], vars[v])); gd.Write();
    TVectorD tot(2); tot[0] = sumN[k][v]; tot[1] = sumD[k][v];  // summed numerator, denominator over all runs
    tot.Write(Form("sum_%s_%s", tags[k], vars[v]));
    printf("runeff: %s %s: %d runs, summed efficiency %.4f (%.0f / %.0f)\n", tags[k], vars[v], n, sumN[k][v] / sumD[k][v], sumN[k][v], sumD[k][v]);
  }
  printf("runeff: read %d per-run files\n", nfile);

  // (2) hot-tower occupancy per run from the skim
  ROOT::EnableImplicitMT(8);
  ROOT::RDataFrame d("skimTree", "/sphenix/tg/tg01/jets/samfred/photon_raa/keep/hadded/auau_data.root");
  const double dPhi = TMath::Pi() / 256;
  auto df = d.Define("t1", Form("Sum(cluster_eta > -0.71 && cluster_eta < -0.53 && abs(cluster_phi - 1.362) < %g && cluster_e > 31 && cluster_e < 34.5)", dPhi))
              .Define("t2", Form("Sum(abs(cluster_eta) < 0.25 && abs(cluster_phi + 0.160) < %g && cluster_e > 34.5 && cluster_e < 37)", dPhi))
              .Define("ctl", "Sum(cluster_e > 15)")
              .Define("runD", "double(RunNumber)");
  const int nb = r1 - r0;
  auto hev = df.Histo1D({"h_events_run", "skim events;run;events", nb, (double)r0, (double)r1}, "runD");
  auto h1 = df.Define("w", "double(t1)").Histo1D({"h_tower1_run", "tower1 clusters (#phi 1.362, E 31-34.5 GeV);run;clusters", nb, (double)r0, (double)r1}, "runD", "w");
  auto h2 = df.Define("w", "double(t2)").Histo1D({"h_tower2_run", "tower2 clusters (#phi -0.160, E 34.5-37 GeV);run;clusters", nb, (double)r0, (double)r1}, "runD", "w");
  auto hc = df.Define("w", "double(ctl)").Histo1D({"h_control_run", "clusters E > 15 GeV;run;clusters", nb, (double)r0, (double)r1}, "runD", "w");
  fout->cd();
  hev->Write(); h1->Write(); h2->Write(); hc->Write();

  // summary: in how many runs does each tower appear, and is the rate per E > 15 GeV cluster stable?
  for (auto *h : {h1.GetPtr(), h2.GetPtr()}) {
    int nRun = 0, nHit = 0; double tot = 0, ctl = 0;
    std::vector<double> rate;
    for (int b = 1; b <= nb; b++) {
      if (hev->GetBinContent(b) <= 0) continue;
      nRun++;
      if (h->GetBinContent(b) > 0) nHit++;
      tot += h->GetBinContent(b); ctl += hc->GetBinContent(b);
    }
    // runs grouped by 500 to see whether the rate is constant in time
    printf("%s: %0.f clusters, in %d of %d runs with skim events; rate per E>15 cluster %.4f\n", h->GetName(), tot, nHit, nRun, tot / ctl);
    for (int g0 = 67500; g0 < 79000; g0 += 1000) {
      double t = 0, c = 0; int nr = 0, nh = 0;
      for (int r = g0; r < g0 + 1000; r++) { int b = r - r0 + 1; if (hev->GetBinContent(b) <= 0) continue; nr++; t += h->GetBinContent(b); c += hc->GetBinContent(b); if (h->GetBinContent(b) > 0) nh++; }
      if (nr) printf("    runs %d-%d: %4d runs, %4d with hits, %6.0f clusters, rate %.4f\n", g0, g0 + 999, nr, nh, t, c > 0 ? t / c : 0);
    }
  }
  fout->Close();
  printf("runeff: wrote %s/runeff.root\n", dir.Data());
}
