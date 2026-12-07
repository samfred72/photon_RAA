// pp_bkg_npbfit.C: fraction of non-collision (beam-induced) background among the p+p REGION-A clusters of the analysis
// sample (bit 30 scaled, |vz| < 60 cm, |eta| < 0.7, NPB > 0.5, cluster_iabcd == 0), per analysis pT bin.
// Such clusters get into the vertex sample through an accidental MBD vertex (~2.2% of them have |vz| < 10 cm,
// independent of pT; see pp_bkg_accid.C). The photon ID removes most of them, and the ID class is not available in
// events without a vertex, so the fraction is measured from the NPB-score shape of the region-A clusters themselves:
//   data   region-A NPB distribution in (0.5, 1], 25 bins
//   signal template: PYTHIA region-A clusters (run28_photonjet10 below 22 GeV, run28_photonjet20 above), |vz| < 60
//   bkg    template: data clusters (NPB > 0.5) in bit-30 events WITHOUT a vertex (essentially all non-collision)
// binned Poisson likelihood in f = background fraction, f in [0, 1]; error = Delta(-lnL) = 0.5 interval.
// Caveat: the background template is taken from all ID classes; ID-passing background may be more collision-like.
// Output: hists/ppbkg_pp.root: hf_bkgA (value, symmetric error = larger side), hf_bkgA_lo/_hi (interval edges),
//   hnpb_data_A, hnpb_sig_A, hnpb_bkg (TH2D pT x NPB).
// Usage: root -b -q pp_bkg_npbfit.C
void pp_bkg_npbfit() {
  const TString macrodir = gSystem->DirName(gSystem->GetFromPipe("readlink -f " + TString(__FILE__)));
  const TString hd = TString(gSystem->DirName(macrodir)) + "/hists";
  const TString H = "/sphenix/tg/tg01/jets/samfred/photon_raa/keep/hadded";
  const double ed[] = {10, 12, 14, 16, 18, 20, 22, 24, 26, 28, 32};
  const int nb = 10, nn = 25;
  gSystem->mkdir(hd, true);
  TFile fo(hd + "/ppbkg_pp.root", "RECREATE");
  TH2D * hD = new TH2D("hnpb_data_A", "p+p data region A, |z_{vtx}| < 60 cm;cluster #it{p}_{T} [GeV];NPB score", nb, ed, nn, 0.5, 1.0);
  TH2D * hS = new TH2D("hnpb_sig_A", "PYTHIA region A, |z_{vtx}| < 60 cm;cluster #it{p}_{T} [GeV];NPB score", nb, ed, nn, 0.5, 1.0);
  TH2D * hB = new TH2D("hnpb_bkg", "p+p data, events without a vertex;cluster #it{p}_{T} [GeV];NPB score", nb, ed, nn, 0.5, 1.0);
  auto loop = [&](const TString & file, bool data, double ptlo, double pthi) {
    TFile f(file);
    TTree * t = (TTree *)f.Get("skimTree");
    if (!t) { printf("pp_bkg_npbfit: no skimTree in %s\n", file.Data()); return; }
    bool sc[64] = {0};
    float vz = 0;
    std::vector<float> * pt = nullptr, * eta = nullptr, * npb = nullptr;
    std::vector<int> * iabcd = nullptr;
    t->SetBranchStatus("*", 0);
    for (auto b : {"mbd_vz", "cluster_pt", "cluster_eta", "cluster_npb", "cluster_iabcd"}) t->SetBranchStatus(b, 1);
    if (data) t->SetBranchStatus("ScaledTriggerVector", 1), t->SetBranchAddress("ScaledTriggerVector", sc);
    t->SetBranchAddress("mbd_vz", &vz), t->SetBranchAddress("cluster_pt", &pt), t->SetBranchAddress("cluster_eta", &eta);
    t->SetBranchAddress("cluster_npb", &npb), t->SetBranchAddress("cluster_iabcd", &iabcd);
    for (Long64_t i = 0; i < t->GetEntries(); i++) {
      t->GetEntry(i);
      if (data && !sc[30]) continue;
      const bool V = std::isfinite(vz), V10 = V && fabs(vz) < 60;  // p+p analysis window (histmaker.C zcut)
      for (size_t k = 0; k < pt->size(); k++) {
        const double p = pt->at(k), s = npb->at(k);
        if (fabs(eta->at(k)) > 0.7 || !(s > 0.5) || p < ptlo || p >= pthi) continue;
        const int r = (V && k < iabcd->size()) ? iabcd->at(k) : -1;
        const double ss = std::min(s, 0.99999);
        if (data) { if (!V) hB->Fill(p, ss); else if (V10 && r == 0) hD->Fill(p, ss); }
        else if (V10 && r == 0) hS->Fill(p, ss);
      }
    }
  };
  loop(H + "/pp_data.root", true, 0, 1e9);
  loop(H + "/pp_photon_sim/run28_photonjet10.root", false, 0, 22);
  loop(H + "/pp_photon_sim/run28_photonjet20.root", false, 22, 1e9);
  fo.cd();
  TH1D * hf = new TH1D("hf_bkgA", "non-collision fraction of p+p region-A clusters (NPB template fit);cluster #it{p}_{T} [GeV];f_{bkg}", nb, ed);
  TH1D * hlo = (TH1D *)hf->Clone("hf_bkgA_lo"), * hhi = (TH1D *)hf->Clone("hf_bkgA_hi");
  printf("pp_bkg_npbfit: region-A background fraction from the NPB shape\n  pT     N_A(data)  N(sim)  N(bkg tmpl)  f_bkg   interval\n");
  for (int b = 1; b <= nb; b++) {
    TH1D * d = hD->ProjectionY("d", b, b), * s = hS->ProjectionY("s", b, b), * g = hB->ProjectionY("g", b, b);
    const double nd = d->Integral(), ns = s->Integral(), ng = g->Integral();
    if (nd <= 0 || ns <= 0 || ng <= 0) continue;
    s->Scale(1. / ns), g->Scale(1. / ng);
    auto nll = [&](double f) {
      double L = 0;
      for (int j = 1; j <= nn; j++) {
        const double mu = nd * ((1 - f) * s->GetBinContent(j) + f * g->GetBinContent(j));
        if (mu > 0) L += mu - d->GetBinContent(j) * log(mu);
      }
      return L;
    };
    double fb = 0, Lb = 1e300;
    for (double f = 0; f <= 1.00001; f += 0.001) { const double L = nll(f); if (L < Lb) Lb = L, fb = f; }
    double lo = fb, hi = fb;
    while (lo > 0.0005 && nll(lo - 0.001) - Lb < 0.5) lo -= 0.001;
    while (hi < 0.9995 && nll(hi + 0.001) - Lb < 0.5) hi += 0.001;
    hf->SetBinContent(b, fb), hf->SetBinError(b, std::max(fb - lo, hi - fb));
    hlo->SetBinContent(b, lo), hhi->SetBinContent(b, hi);
    printf("  %2.0f-%2.0f  %8.0f  %7.0f  %9.0f    %.3f   [%.3f, %.3f]\n", ed[b - 1], ed[b], nd, ns, ng, fb, lo, hi);
  }
  fo.Write();
  TNamed("info", "NPB template fit of p+p region-A clusters; see pp_bkg_npbfit.C").Write();
  printf("pp_bkg_npbfit: wrote %s/ppbkg_pp.root\n", hd.Data());
}
