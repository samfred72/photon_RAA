// period_maps.C: calculation. Where does Photon 12 miss clusters, per run period?
// Sample: hadded Au+Au data skim, MB scaled (bit 14) events with |vz| < 10 cm, in runs where Photon 12 is used
// (trigeff runinfo photon12_used == 1, status 0), excluding the dead runs (0 fired, list from notfired_study.root).
// Leading cluster with |eta| < 0.7 and ET > 15 GeV (above the turn-on). Missed = Photon 12 live bit (23) not set.
// Run periods (collaborator): P1 < 69000, P2 69000-73599, P3 73600-75843, P4 75844-76155, P5 >= 76156.
// Output: output/period_maps.root with, per period p = 1..5:
//   all_p<p>, miss_p<p>   TH2D eta x phi in 8x8-tower blocks (12 x 32 over |eta| < 1.1, aligned to tower edges)
//   frac_p<p>             miss / all (fraction missed; empty blocks left empty)
//   tall_p<p>, tmiss_p<p> the same at single-tower binning (96 x 256)
//   fall_p<p>, fmiss_p<p>, ffrac_p<p>  100 x 100 bins over |eta| < 0.7, -pi < phi < pi
// Usage: root -b -q period_maps.C      then: root -b -q draw_period_maps.C
void period_maps() {
  const TString dir = TString(gSystem->DirName(gSystem->GetFromPipe("readlink -f " + TString(__FILE__)))) + "/output";
  std::set<int> dead;
  {
    TFile f(dir + "/notfired_study.root");
    TObject *o = f.Get("dead_runs");
    if (!o) { printf("period_maps: no dead_runs in notfired_study.root (run notfired_study.C)\n"); return; }
    auto *t = TString(o->GetTitle()).Tokenize(" ");
    for (auto *s : *t) dead.insert(TString(s->GetName()).Atoi());
  }
  std::set<int> used;
  {
    TFile f(dir + "/trigeff_auau_merged.root");
    auto *t = (TTree *)f.Get("runinfo");
    int run = 0, u = 0, st = 0;
    t->SetBranchAddress("run", &run); t->SetBranchAddress("photon12_used", &u); t->SetBranchAddress("status", &st);
    for (Long64_t i = 0; i < t->GetEntries(); i++) { t->GetEntry(i); if (u == 1 && st == 0 && !dead.count(run)) used.insert(run); }
  }
  printf("period_maps: %zu runs (Photon 12 used, %zu dead runs excluded)\n", used.size(), dead.size());
  const int edges[6] = {0, 69000, 73600, 75844, 76156, 1000000};
  auto period = [edges](int r) { for (int i = 0; i < 5; i++) if (r >= edges[i] && r < edges[i + 1]) return i + 1; return 0; };

  ROOT::EnableImplicitMT(8);
  ROOT::RDataFrame d("skimTree", "/sphenix/tg/tg01/jets/samfred/photon_raa/keep/hadded/auau_data.root");
  auto df = d.Filter([used](int r) { return used.count(r) > 0; }, {"RunNumber"})
              .Filter("ScaledTriggerVector[14] && std::isfinite(mbd_vz) && abs(mbd_vz) < 10")
              .Define("acc", "abs(cluster_eta) < 0.7")
              .Define("ilead", "(int)ROOT::VecOps::ArgMax(cluster_pt * acc)")
              .Filter("acc[ilead] && cluster_pt[ilead] > 15")
              .Define("eta", "cluster_eta[ilead]").Define("phi", "cluster_phi[ilead]")
              .Define("missed", "!(bool)LiveTriggerVector[23]")
              .Define("period", period, {"RunNumber"});
  const char *pt[5] = {"runs < 69000", "runs 69000-73599", "runs 73600-75843", "runs 75844-76155", "runs #geq 76156"};
  std::vector<ROOT::RDF::RResultPtr<TH2D>> hA, hM, tA, tM, fA, fM;
  for (int p = 1; p <= 5; p++) {
    auto q = df.Filter(Form("period == %d", p));
    hA.push_back(q.Histo2D({Form("all_p%d", p), Form("%s: leading clusters E_{T} > 15 GeV;#eta;#phi", pt[p - 1]), 12, -1.1, 1.1, 32, -M_PI, M_PI}, "eta", "phi"));
    hM.push_back(q.Filter("missed").Histo2D({Form("miss_p%d", p), Form("%s: Photon 12 missed;#eta;#phi", pt[p - 1]), 12, -1.1, 1.1, 32, -M_PI, M_PI}, "eta", "phi"));
    tA.push_back(q.Histo2D({Form("tall_p%d", p), Form("%s: leading clusters E_{T} > 15 GeV;#eta;#phi", pt[p - 1]), 96, -1.1, 1.1, 256, -M_PI, M_PI}, "eta", "phi"));
    fA.push_back(q.Histo2D({Form("fall_p%d", p), Form("%s: leading clusters E_{T} > 15 GeV;#eta;#phi", pt[p - 1]), 100, -0.7, 0.7, 100, -M_PI, M_PI}, "eta", "phi"));
    fM.push_back(q.Filter("missed").Histo2D({Form("fmiss_p%d", p), Form("%s: Photon 12 missed;#eta;#phi", pt[p - 1]), 100, -0.7, 0.7, 100, -M_PI, M_PI}, "eta", "phi"));
    tM.push_back(q.Filter("missed").Histo2D({Form("tmiss_p%d", p), Form("%s: Photon 12 missed;#eta;#phi", pt[p - 1]), 96, -1.1, 1.1, 256, -M_PI, M_PI}, "eta", "phi"));
  }
  TFile out(dir + "/period_maps.root", "RECREATE");
  for (int p = 0; p < 5; p++) {
    hA[p]->Write(); hM[p]->Write(); tA[p]->Write(); tM[p]->Write(); fA[p]->Write(); fM[p]->Write();
    auto *ff = (TH2D *)fM[p]->Clone(Form("ffrac_p%d", p + 1));
    ff->SetTitle(Form("%s: fraction missed;#eta;#phi", pt[p]));
    ff->Reset();
    for (int x = 1; x <= ff->GetNbinsX(); x++) for (int y = 1; y <= ff->GetNbinsY(); y++) {
      const double a = fA[p]->GetBinContent(x, y);
      if (a > 0) ff->SetBinContent(x, y, fM[p]->GetBinContent(x, y) / a);
    }
    ff->Write();
    auto *fr = (TH2D *)hM[p]->Clone(Form("frac_p%d", p + 1));
    fr->SetTitle(Form("%s: fraction missed;#eta;#phi", pt[p]));
    fr->Reset();
    for (int x = 1; x <= fr->GetNbinsX(); x++) for (int y = 1; y <= fr->GetNbinsY(); y++) {
      const double a = hA[p]->GetBinContent(x, y);
      if (a > 0) fr->SetBinContent(x, y, hM[p]->GetBinContent(x, y) / a);
    }
    fr->Write();
    printf("period %d (%s): %.0f clusters, %.0f missed (%.3f)\n", p + 1, pt[p], hA[p]->GetEntries(), hM[p]->GetEntries(),
           hM[p]->GetEntries() / hA[p]->GetEntries());
  }
  TNamed("selection", "MB scaled, |v_{z}| < 10 cm, leading cluster |#eta| < 0.7, E_{T} > 15 GeV, dead runs excluded").Write();
  out.Close();
  printf("period_maps: wrote %s/period_maps.root\n", dir.Data());
}
