// trig27_31_spectra.C: leading-cluster (|eta| < 0.7) pT spectra of p+p events with live bit 31 "Photon 5 GeV" (no MBD
// requirement) and live bit 27 "Photon 5 GeV + MBD NS >= 1", plus their ratio (27/31, binomial: 27 is a subset of 31),
// for four selections: s0 none, s1 leading-cluster NPB > 0.5, s2 vertex |vz| < 10 cm, s3 NPB > 0.5 and |vz| < 10 cm.
// Input: keep/hadded/pp_data.root (skim: >= 1 cluster with pT > 10 GeV, no trigger/vertex cut).
// Output: hists/trig27_31_pp.root: h31_s<i>, h27_s<i> (counts), hratio_s<i>.
// Usage: root -b -q trig27_31_spectra.C
void trig27_31_spectra(double npbCut = 0.5, double vzCut = 10.) {
  const TString macrodir = gSystem->DirName(gSystem->GetFromPipe("readlink -f " + TString(__FILE__)));
  const TString histdir = TString(gSystem->DirName(macrodir)) + "/hists";
  TFile f("/sphenix/tg/tg01/jets/samfred/photon_raa/keep/hadded/pp_data.root");
  TTree * t = (TTree *)f.Get("skimTree");
  if (!t) { printf("trig27_31_spectra: no skimTree\n"); return; }
  bool lv[64] = {0};
  float vz = 0;
  std::vector<float> * pt = nullptr, * eta = nullptr, * npb = nullptr;
  t->SetBranchStatus("*", 0);
  for (auto b : {"LiveTriggerVector", "mbd_vz", "cluster_pt", "cluster_eta", "cluster_npb"}) t->SetBranchStatus(b, 1);
  t->SetBranchAddress("LiveTriggerVector", lv), t->SetBranchAddress("mbd_vz", &vz);
  t->SetBranchAddress("cluster_pt", &pt), t->SetBranchAddress("cluster_eta", &eta), t->SetBranchAddress("cluster_npb", &npb);
  const double ed[] = {10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 28, 30, 32, 36, 40};
  const int nb = sizeof(ed) / sizeof(double) - 1, ns = 4;
  const TString sl[ns] = {"no NPB/vertex cut", Form("NPB > %g", npbCut), Form("|#it{z}_{vtx}| < %g cm", vzCut),
                          Form("NPB > %g, |#it{z}_{vtx}| < %g cm", npbCut, vzCut)};
  gSystem->mkdir(histdir, true);
  TFile fo(histdir + "/trig27_31_pp.root", "RECREATE");
  TH1D * h31[ns], * h27[ns];
  for (int s = 0; s < ns; s++) {
    h31[s] = new TH1D(Form("h31_s%d", s), "live bit 31 Photon 5 GeV, " + sl[s] + ";leading cluster #it{p}_{T} [GeV];events", nb, ed);
    h27[s] = new TH1D(Form("h27_s%d", s), "live bit 27 Photon 5 GeV + MBD NS #geq 1, " + sl[s] + ";leading cluster #it{p}_{T} [GeV];events", nb, ed);
    h31[s]->Sumw2(), h27[s]->Sumw2();
  }
  for (Long64_t i = 0; i < t->GetEntries(); i++) {
    t->GetEntry(i);
    if (!lv[31] && !lv[27]) continue;
    int il = -1;
    for (size_t k = 0; k < pt->size(); k++) if (fabs(eta->at(k)) < 0.7 && (il < 0 || pt->at(k) > pt->at(il))) il = k;
    if (il < 0) continue;
    const bool N = npb->at(il) > npbCut, V = std::isfinite(vz) && fabs(vz) < vzCut;
    const bool sel[ns] = {true, N, V, N && V};
    for (int s = 0; s < ns; s++) {
      if (!sel[s]) continue;
      if (lv[31]) h31[s]->Fill(pt->at(il));
      if (lv[27]) h27[s]->Fill(pt->at(il));
    }
  }
  for (int s = 0; s < ns; s++) {
    TH1D * hr = (TH1D *)h27[s]->Clone(Form("hratio_s%d", s));
    hr->Divide(h27[s], h31[s], 1, 1, "B");
    hr->SetTitle(sl[s] + ";leading cluster #it{p}_{T} [GeV];bit 27 / bit 31");
    printf("  %-40s bit 31 %9.0f  bit 27 %9.0f  ratio %.4f\n", sl[s].Data(), h31[s]->Integral(), h27[s]->Integral(), h27[s]->Integral() / h31[s]->Integral());
  }
  fo.Write();
  printf("trig27_31_spectra: wrote %s/trig27_31_pp.root\n", histdir.Data());
}
