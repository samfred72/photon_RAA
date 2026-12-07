// zacc_pp.C: z-vertex acceptance check for the p+p normalization. compute_raa.C uses
//   sigma = S(|z|<10) / (L_all * f_z^data * eps_vtx^sim * eps_pp),   eps_pp = N_reco(|z|<10) / (N_truth(vtx) * f_z^sim)
// so sigma is proportional to f_z^sim / f_z^data. PPG12 instead takes the whole z acceptance from simulation. The two agree only if
// data and simulation have the same P(|z| < 10 | vertex) for photon events. This macro measures the reconstructed
// MBD z_vtx distribution in
//   data: bit 30 scaled events whose leading |eta|<0.7, NPB > 0.5 cluster with 14 <= pT < 32 GeV is in region A
//   sim:  PYTHIA photon SI + DI (photonjet5/10/20 [_double]), weight w_event (w_active == 1), (a) all weighted events
//         with a vertex (= hvtx_sim of histmaker.C, f_z^sim of compute_raa.C) and (b) the same region-A selection
// Output: hists/zacc_pp.root: hz_data_A, hz_sim_all, hz_sim_A (z_vtx, 1 cm bins, |z| < 200 plus under/overflow),
//   TParameters f10_*, f60_* (= P(|z|<10 | vertex), P(|z|<60 | vertex)).
// Usage: root -b -q zacc_pp.C
void zacc_pp() {
  const TString macrodir = gSystem->DirName(gSystem->GetFromPipe("readlink -f " + TString(__FILE__)));
  const TString hd = TString(gSystem->DirName(macrodir)) + "/hists", H = "/sphenix/tg/tg01/jets/samfred/photon_raa/keep/hadded";
  TFile fo(hd + "/zacc_pp.root", "RECREATE");
  TH1D * hD = new TH1D("hz_data_A", "data, region-A photon events;#it{z}_{vtx} [cm];events", 400, -200, 200);
  TH1D * hSa = new TH1D("hz_sim_all", "PYTHIA, all weighted events with a vertex;#it{z}_{vtx} [cm];weighted events", 400, -200, 200);
  TH1D * hSA = new TH1D("hz_sim_A", "PYTHIA, region-A photon events;#it{z}_{vtx} [cm];weighted events", 400, -200, 200);
  for (TH1D * h : {hD, hSa, hSA}) h->Sumw2();
  auto loop = [&](const TString & file, bool data) {
    TFile f(file);
    TTree * t = (TTree *)f.Get("skimTree");
    if (!t) { printf("zacc_pp: no skimTree in %s\n", file.Data()); return; }
    bool sc[64] = {0};
    float vz = 0;
    double w = 1;
    int wa = 1;
    std::vector<float> * pt = nullptr, * eta = nullptr, * npb = nullptr;
    std::vector<int> * iabcd = nullptr;
    t->SetBranchStatus("*", 0);
    for (auto b : {"mbd_vz", "cluster_pt", "cluster_eta", "cluster_npb", "cluster_iabcd"}) t->SetBranchStatus(b, 1);
    t->SetBranchAddress("mbd_vz", &vz), t->SetBranchAddress("cluster_pt", &pt), t->SetBranchAddress("cluster_eta", &eta);
    t->SetBranchAddress("cluster_npb", &npb), t->SetBranchAddress("cluster_iabcd", &iabcd);
    if (data) t->SetBranchStatus("ScaledTriggerVector", 1), t->SetBranchAddress("ScaledTriggerVector", sc);
    else {
      for (auto b : {"w_event", "w_active"}) t->SetBranchStatus(b, 1);
      t->SetBranchAddress("w_event", &w), t->SetBranchAddress("w_active", &wa);
    }
    for (Long64_t i = 0; i < t->GetEntries(); i++) {
      t->GetEntry(i);
      if (data && !sc[30]) continue;
      const double ww = data ? 1. : (wa == 1 ? w : 0.);
      if (ww == 0 || !std::isfinite(vz)) continue;
      if (!data) hSa->Fill(vz, ww);
      int il = -1;
      for (size_t k = 0; k < pt->size(); k++)
        if (fabs(eta->at(k)) < 0.7 && npb->at(k) > 0.5 && (il < 0 || pt->at(k) > pt->at(il))) il = k;
      if (il < 0 || pt->at(il) < 14 || pt->at(il) >= 32 || il >= (int)iabcd->size() || iabcd->at(il) != 0) continue;
      (data ? hD : hSA)->Fill(vz, ww);
    }
    printf("zacc_pp: done %s\n", file.Data());
  };
  loop(H + "/pp_data.root", true);
  for (TString s : {"pp_photon_sim/run28_photonjet5", "pp_photon_sim/run28_photonjet10", "pp_photon_sim/run28_photonjet20",
                    "pp_photon_di/run28_photonjet5_double", "pp_photon_di/run28_photonjet10_double", "pp_photon_di/run28_photonjet20_double"})
    loop(H + "/" + s + ".root", false);
  fo.cd();
  auto frac = [](TH1D * h, double zc) {
    const double all = h->Integral(0, h->GetNbinsX() + 1);
    return all > 0 ? h->Integral(h->FindBin(-zc + 1e-6), h->FindBin(zc - 1e-6)) / all : 0.;
  };
  printf("zacc_pp: P(|z|<10 | vtx)  P(|z|<60 | vtx)  P(|z|<10 | |z|<60)   mean   RMS(|z|<60)\n");
  for (auto p : {std::make_pair(hD, "data_A"), std::make_pair(hSa, "sim_all"), std::make_pair(hSA, "sim_A")}) {
    const double f10 = frac(p.first, 10), f60 = frac(p.first, 60);
    TH1D * c = (TH1D *)p.first->Clone("tmp");
    c->GetXaxis()->SetRangeUser(-60, 60);
    printf("  %-8s  %.4f           %.4f           %.4f            %6.2f  %6.2f\n", p.second, f10, f60, f60 > 0 ? f10 / f60 : 0, c->GetMean(), c->GetRMS());
    delete c;
    TParameter<double>(Form("f10_%s", p.second), f10).Write();
    TParameter<double>(Form("f60_%s", p.second), f60).Write();
  }
  hD->Write(), hSa->Write(), hSA->Write();
  fo.Close();
}
