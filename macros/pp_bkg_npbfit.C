// pp_bkg_npbfit.C: fraction of non-collision (beam-induced) background among the p+p REGION-A clusters of the analysis
// sample (bit 30 scaled, |vz| < 60 cm, |eta| < 0.7, NPB > 0.5, cluster_iabcd == 0), per analysis pT bin.
// Such clusters get into the vertex sample through an accidental MBD vertex (see pp_bkg_accid.C). The photon ID removes
// most of them, and the ID class is not available in events without a vertex, so the fraction is measured from the
// NPB-score shape of the region-A clusters themselves:
//   data   region-A NPB distribution in (0.5, 1], 25 bins
//   signal template: PYTHIA region-A clusters (run28_photonjet10 below 22 GeV, run28_photonjet20 above), |vz| < 60
//   bkg    template: data clusters (NPB > 0.5, any ID class) in bit-30 events WITHOUT a vertex, MINUS the expected
//          collision clusters among them (collSub = 1, nominal). Bit 30 "Photon 4 GeV" has no MBD requirement, and a
//          collision event has no vertex when the MBD finds none (~25% of collisions inside |z| < 60 cm). Events with a
//          valid vertex beyond 60 cm do not reach the skims (the producer stores no clusters for them), so they are not in
//          this sample. The collision part is predicted from reweighted SI+DI PYTHIA (truth-vertex weights w_z_p<p> of
//          hists/vtxeff_pp.root, luminosity-weighted periods, DI fractions as vtx_eff_pp.C; samples in their
//          leading-truth-photon windows). The simulation stores no clusters in events without a reco vertex, so:
//          normalization = R(pT) x N_data(clusters, any class, NPB > 0.5, in events with |vz| < 60), with
//          R = N_sim(events without a vertex) / N_sim(events with |vz| < 60) by leading truth photon pT; shape = NPB of
//          vertex-tagged PYTHIA clusters (any class) as a proxy (the NPB BDT takes vertexz as an input, and what the
//          producer uses for it without a vertex is not recorded: a shape uncertainty not covered by the variation).
//          Negative bins of the subtracted template are set to 0.
// binned Poisson likelihood in f = background fraction, f in [0, 1]; stat. error = Delta(-lnL) = 0.5 interval.
// Systematic: the collision-subtraction normalization x0.7 / x1.3 (photon-event MBD efficiency stands in for the mostly
// jet-like data clusters); the larger deviation goes in quadrature with the stat. error into hf_bkgA's error.
// Caveat: the background template is taken from all ID classes; ID-passing background may be more collision-like.
// Output: hists/ppbkg_pp.root: hf_bkgA (value, error = stat (+) sys), hf_bkgA_lo/_hi (stat. interval edges),
//   hf_bkgA_nosub (old method, no collision subtraction), hf_bkgA_klo/_khi (normalization variations),
//   hR_nv (sim R), htmpl_purity (non-collision share of the no-vertex template), hnpb_data_A, hnpb_sig_A,
//   hnpb_bkg_raw (no-vertex data), hnpb_coll_nv (expected collision part, normalized), hnpb_bkg (subtracted) (TH2D pT x NPB).
// Usage: root -b -q pp_bkg_npbfit.C        ('pp_bkg_npbfit.C(0)': old method without the collision subtraction)
namespace pbf {
const double ed[] = {10, 12, 14, 16, 18, 20, 22, 24, 26, 28, 32};
const int nb = 10, nn = 25;
const double fdNom[2] = {0.224, 0.079};  // DI fractions, 0 mrad / 1.5 mrad (as vtx_eff_pp.C)
}  // namespace pbf

void pp_bkg_npbfit(int collSub = 1) {
  using namespace pbf;
  const TString macrodir = gSystem->DirName(gSystem->GetFromPipe("readlink -f " + TString(__FILE__)));
  const TString hd = TString(gSystem->DirName(macrodir)) + "/hists";
  const TString H = "/sphenix/tg/tg01/jets/samfred/photon_raa/keep/hadded";
  gSystem->mkdir(hd, true);

  // truth-vertex weights and period luminosities (vtx_eff_pp.C)
  TH1 * wz[2] = {nullptr, nullptr};
  double Lp[2] = {0, 0};
  if (collSub) {
    TFile * fv = TFile::Open(hd + "/vtxeff_pp.root");
    if (!fv || fv->IsZombie()) { printf("pp_bkg_npbfit: needs hists/vtxeff_pp.root (vtx_eff_pp.C), or collSub = 0\n"); return; }
    for (int p = 0; p < 2; p++) {
      wz[p] = (TH1 *)fv->Get(Form("w_z_p%d", p));
      auto * l = (TParameter<double> *)fv->Get(Form("L_p%d", p));
      if (!wz[p] || !l) { printf("pp_bkg_npbfit: w_z_p%d / L_p%d missing in vtxeff_pp.root\n", p, p); return; }
      wz[p] = (TH1 *)wz[p]->Clone(Form("wz%d", p)), wz[p]->SetDirectory(nullptr), Lp[p] = l->GetVal();
    }
  }

  TFile fo(hd + "/ppbkg_pp.root", "RECREATE");
  TH2D * hD = new TH2D("hnpb_data_A", "p+p data region A, |z_{vtx}| < 60 cm;cluster #it{p}_{T} [GeV];NPB score", nb, ed, nn, 0.5, 1.0);
  TH2D * hS = new TH2D("hnpb_sig_A", "PYTHIA region A, |z_{vtx}| < 60 cm;cluster #it{p}_{T} [GeV];NPB score", nb, ed, nn, 0.5, 1.0);
  TH2D * hB0 = new TH2D("hnpb_bkg_raw", "p+p data, events without a vertex;cluster #it{p}_{T} [GeV];NPB score", nb, ed, nn, 0.5, 1.0);
  TH1D * hDV = new TH1D("hn_data_vtx_all", "p+p data clusters (any class, NPB > 0.5) in events with |z_{vtx}| < 60;cluster #it{p}_{T} [GeV];clusters", nb, ed);
  // sim, per period p and pool q (0 SI, 1 DI): no-vertex NPB shape, vertex-tagged count, generated-event weight sum
  TH2D * hCnv[2][2];
  TH1D * hCv[2][2], * hEnv[2][2];  // hCv/hEnv: events with |vz| < 60 / without a vertex, by leading truth photon pT
  double G[2][2] = {{0, 0}, {0, 0}};
  for (int p = 0; p < 2; p++)
    for (int q = 0; q < 2; q++) {
      hCnv[p][q] = new TH2D(Form("cnv_%d%d", p, q), "", nb, ed, nn, 0.5, 1.0), hCnv[p][q]->SetDirectory(nullptr), hCnv[p][q]->Sumw2();
      hCv[p][q] = new TH1D(Form("cv_%d%d", p, q), "", nb, ed), hCv[p][q]->SetDirectory(nullptr), hCv[p][q]->Sumw2();
      hEnv[p][q] = new TH1D(Form("env_%d%d", p, q), "", nb, ed), hEnv[p][q]->SetDirectory(nullptr), hEnv[p][q]->Sumw2();
    }

  enum Kind { kData, kSigTmpl, kColl };
  auto loop = [&](const TString & file, Kind kind, double ptlo, double pthi, bool di, double tlo, double thi) {
    TFile f(file);
    TTree * t = (TTree *)f.Get("skimTree");
    if (!t) { printf("pp_bkg_npbfit: no skimTree in %s\n", file.Data()); return false; }
    if (kind == kColl && (!t->GetBranch("truth_vz") || (di && !t->GetBranch("truth_mbvz")))) {
      printf("pp_bkg_npbfit: %s has no truth_vz/truth_mbvz (re-skim with the current skim_keep)\n", file.Data());
      return false;
    }
    bool sc[64] = {0};
    float vz = 0, tvz = 0, tmb = 0;
    std::vector<float> * pt = nullptr, * eta = nullptr, * npb = nullptr, * tpt = nullptr, * teta = nullptr;
    std::vector<int> * iabcd = nullptr;
    t->SetBranchStatus("*", 0);
    for (auto b : {"mbd_vz", "cluster_pt", "cluster_eta", "cluster_npb", "cluster_iabcd"}) t->SetBranchStatus(b, 1);
    if (kind == kData) t->SetBranchStatus("ScaledTriggerVector", 1), t->SetBranchAddress("ScaledTriggerVector", sc);
    t->SetBranchAddress("mbd_vz", &vz), t->SetBranchAddress("cluster_pt", &pt), t->SetBranchAddress("cluster_eta", &eta);
    t->SetBranchAddress("cluster_npb", &npb), t->SetBranchAddress("cluster_iabcd", &iabcd);
    if (kind == kColl) {
      for (auto b : {"truth_vz", "truth_photon_pt", "truth_photon_eta"}) t->SetBranchStatus(b, 1);
      t->SetBranchAddress("truth_vz", &tvz), t->SetBranchAddress("truth_photon_pt", &tpt), t->SetBranchAddress("truth_photon_eta", &teta);
      if (di) t->SetBranchStatus("truth_mbvz", 1), t->SetBranchAddress("truth_mbvz", &tmb);
    }
    for (Long64_t i = 0; i < t->GetEntries(); i++) {
      t->GetEntry(i);
      if (kind == kData && !sc[30]) continue;
      const bool V = std::isfinite(vz), V60 = V && fabs(vz) < 60;  // p+p analysis window (histmaker.C zcut)
      double w[2] = {1, 1};
      if (kind == kColl) {
        float lead = 0;
        for (size_t k = 0; k < tpt->size(); k++) if (fabs(teta->at(k)) < 1.5 && tpt->at(k) > lead) lead = tpt->at(k);
        if (!(lead >= tlo && lead < thi) || !std::isfinite(tvz) || (di && !std::isfinite(tmb))) continue;
        for (int p = 0; p < 2; p++) {
          auto wf = [&](float z) { return wz[p]->GetBinContent(wz[p]->FindBin(std::clamp(z, -199.9f, 199.9f))); };
          w[p] = di ? wf(tvz) * wf(tmb) : wf(tvz);
          G[p][di] += w[p];
        }
        if (V && !V60) continue;  // vertex beyond 60 cm: such data events carry no clusters
        // simulation stores NO clusters in events without a reco vertex, so the collision part of the no-vertex data is
        // normalized per event (leading truth photon pT) and its NPB shape is taken from vertex-tagged clusters
        if (lead >= ptlo && lead < pthi)
          for (int q = 0; q < 2; q++) (V ? hCv[q][di] : hEnv[q][di])->Fill(lead, w[q]);
        if (!V) continue;
      }
      for (size_t k = 0; k < pt->size(); k++) {
        const double p = pt->at(k), s = npb->at(k);
        if (fabs(eta->at(k)) > 0.7 || !(s > 0.5) || p < ptlo || p >= pthi) continue;
        const int r = (V && k < iabcd->size()) ? iabcd->at(k) : -1;
        const double ss = std::min(s, 0.99999);
        if (kind == kData) {
          if (!V) hB0->Fill(p, ss);
          else if (V60) { hDV->Fill(p); if (r == 0) hD->Fill(p, ss); }
        } else if (kind == kSigTmpl) {
          if (V60 && r == 0) hS->Fill(p, ss);
        } else {
          for (int q = 0; q < 2; q++) hCnv[q][di]->Fill(p, ss, w[q]);  // vertex-tagged collision clusters: NPB shape proxy
        }
      }
    }
    return true;
  };
  loop(H + "/pp_data.root", kData, 0, 1e9, false, 0, 0);
  loop(H + "/pp_photon_sim/run28_photonjet10.root", kSigTmpl, 0, 22, false, 0, 0);
  loop(H + "/pp_photon_sim/run28_photonjet20.root", kSigTmpl, 22, 1e9, false, 0, 0);

  // expected collision clusters in the no-vertex data: shape and R per pT bin
  TH2D * hCN = (TH2D *)hB0->Clone("hnpb_coll_nv");
  hCN->Reset(), hCN->SetTitle("expected collision clusters in no-vertex data (PYTHIA shape x R x N_{data}^{vtx});cluster #it{p}_{T} [GeV];NPB score");
  TH1D * hR = (TH1D *)hDV->Clone("hR_nv");
  hR->Reset(), hR->SetTitle("PYTHIA N(no vertex) / N(|z_{vtx}| < 60), clusters NPB > 0.5;cluster #it{p}_{T} [GeV];R");
  if (collSub) {
    struct S { const char * f; double lo, hi; bool di; };
    const S ss[6] = {{"pp_photon_sim/run28_photonjet5", 0, 14, false}, {"pp_photon_sim/run28_photonjet10", 14, 22, false},
                     {"pp_photon_sim/run28_photonjet20", 22, 1e30, false}, {"pp_photon_di/run28_photonjet5_double", 0, 14, true},
                     {"pp_photon_di/run28_photonjet10_double", 14, 22, true}, {"pp_photon_di/run28_photonjet20_double", 22, 1e30, true}};
    // each sample contributes the clusters of its own truth window; pools normalized per generated (windowed) event
    // within each sample family, so G is accumulated per family: simplest is per-sample normalization below
    for (const S & s : ss) {
      double G0[2] = {G[0][s.di], G[1][s.di]};
      TH2D * nvBefore[2];
      TH1D * vBefore[2], * eBefore[2];
      for (int p = 0; p < 2; p++) nvBefore[p] = (TH2D *)hCnv[p][s.di]->Clone(), vBefore[p] = (TH1D *)hCv[p][s.di]->Clone(), eBefore[p] = (TH1D *)hEnv[p][s.di]->Clone();
      // clusters only in the sample's own pT window, so no bin mixes samples (no cross-section weights needed)
      if (!loop(H + "/" + s.f + ".root", kColl, s.lo, s.hi, s.di, s.lo, s.hi)) { printf("pp_bkg_npbfit: collision subtraction impossible\n"); return; }
      // keep this sample's contribution normalized per its generated events: replace the raw increments by increments / G_sample
      for (int p = 0; p < 2; p++) {
        const double gs = G[p][s.di] - G0[p];
        TH2D * dnv = (TH2D *)hCnv[p][s.di]->Clone();
        dnv->Add(nvBefore[p], -1);
        TH1D * dv = (TH1D *)hCv[p][s.di]->Clone();
        dv->Add(vBefore[p], -1);
        TH1D * de = (TH1D *)hEnv[p][s.di]->Clone();
        de->Add(eBefore[p], -1);
        hEnv[p][s.di]->Reset(), hEnv[p][s.di]->Add(eBefore[p]);
        if (gs > 0) hEnv[p][s.di]->Add(de, 1. / gs);
        delete de, delete eBefore[p];
        hCnv[p][s.di]->Reset(), hCnv[p][s.di]->Add(nvBefore[p]), hCv[p][s.di]->Reset(), hCv[p][s.di]->Add(vBefore[p]);
        if (gs > 0) hCnv[p][s.di]->Add(dnv, 1. / gs), hCv[p][s.di]->Add(dv, 1. / gs);
        delete dnv, delete dv, delete nvBefore[p], delete vBefore[p];
      }
      printf("pp_bkg_npbfit: collision template from %s: G = %.4g / %.4g; per generated event (period 0): no-vertex %.4g, vertex %.4g\n",
             s.f, G[0][s.di] - G0[0], G[1][s.di] - G0[1], hEnv[0][s.di]->Integral(), hCv[0][s.di]->Integral());
    }
    // blend SI/DI per period at f_d, luminosity-weight the periods
    const double Lt = Lp[0] + Lp[1];
    TH2D * nv = (TH2D *)hCnv[0][0]->Clone("nv_tmp");
    TH1D * v = (TH1D *)hCv[0][0]->Clone("v_tmp"), * e = (TH1D *)hEnv[0][0]->Clone("e_tmp");
    nv->Reset(), v->Reset(), e->Reset();
    for (int p = 0; p < 2; p++)
      for (int q = 0; q < 2; q++) {
        const double c = Lp[p] / Lt * (q ? fdNom[p] : 1 - fdNom[p]);
        nv->Add(hCnv[p][q], c), v->Add(hCv[p][q], c), e->Add(hEnv[p][q], c);
      }
    for (int b = 1; b <= nb; b++) {
      double n = 0;
      for (int j = 1; j <= nn; j++) n += nv->GetBinContent(b, j);
      const double R = v->GetBinContent(b) > 0 ? e->GetBinContent(b) / v->GetBinContent(b) : 0;  // events, by truth pT
      hR->SetBinContent(b, R);
      for (int j = 1; j <= nn; j++) hCN->SetBinContent(b, j, n > 0 ? nv->GetBinContent(b, j) / n * R * hDV->GetBinContent(b) : 0);
    }
  }

  fo.cd();
  TH2D * hB = (TH2D *)hB0->Clone("hnpb_bkg");
  hB->SetTitle(collSub ? "no-vertex data minus expected collision clusters;cluster #it{p}_{T} [GeV];NPB score"
                       : "p+p data, events without a vertex;cluster #it{p}_{T} [GeV];NPB score");
  TH1D * hf = new TH1D("hf_bkgA", "non-collision fraction of p+p region-A clusters (NPB template fit);cluster #it{p}_{T} [GeV];f_{bkg}", nb, ed);
  TH1D * hlo = (TH1D *)hf->Clone("hf_bkgA_lo"), * hhi = (TH1D *)hf->Clone("hf_bkgA_hi");
  TH1D * hns = (TH1D *)hf->Clone("hf_bkgA_nosub"), * hkl = (TH1D *)hf->Clone("hf_bkgA_klo"), * hkh = (TH1D *)hf->Clone("hf_bkgA_khi");
  TH1D * hpur = (TH1D *)hf->Clone("htmpl_purity");
  hpur->SetTitle("non-collision share of the no-vertex template;cluster #it{p}_{T} [GeV];1 - N_{coll}/N_{template}");
  // fit of data bin b with the background template raw - kscale * collision part; returns f, lo, hi
  auto fitBin = [&](int b, double kscale, double & lo, double & hi) {
    TH1D * d = hD->ProjectionY("d", b, b), * s = hS->ProjectionY("s", b, b), * g = hB0->ProjectionY("g", b, b);
    TH1D * c = hCN->ProjectionY("c", b, b);
    g->Add(c, -kscale);
    for (int j = 1; j <= nn; j++) if (g->GetBinContent(j) < 0) g->SetBinContent(j, 0);
    const double nd = d->Integral(), ns = s->Integral(), ng = g->Integral();
    lo = hi = 0;
    if (nd <= 0 || ns <= 0) return -1.;
    if (ng <= 0) return 0.;  // nothing left of the background template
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
    lo = hi = fb;
    while (lo > 0.0005 && nll(lo - 0.001) - Lb < 0.5) lo -= 0.001;
    while (hi < 0.9995 && nll(hi + 0.001) - Lb < 0.5) hi += 0.001;
    return fb;
  };
  printf("pp_bkg_npbfit: region-A background fraction from the NPB shape (%s)\n", collSub ? "collision-subtracted no-vertex template" : "raw no-vertex template");
  printf("  pT     N_A(data)  N(tmpl raw)  R_sim  N_coll(exp)  tmpl purity | f_bkg  [stat]           k x0.7  k x1.3 | old (no sub)\n");
  for (int b = 1; b <= nb; b++) {
    double lo, hi, l2, h2;
    const double f0 = fitBin(b, 0., l2, h2);
    const double fn = fitBin(b, collSub ? 1. : 0., lo, hi);
    const double fl = collSub ? fitBin(b, 0.7, l2, h2) : fn, fh = collSub ? fitBin(b, 1.3, l2, h2) : fn;
    if (fn < 0) continue;
    const double nraw = hB0->Integral(b, b, 1, nn), ncoll = hCN->Integral(b, b, 1, nn), pur = nraw > 0 ? 1 - ncoll / nraw : 0;
    const double sys = std::max(fabs(fl - fn), fabs(fh - fn)), st = std::max(fn - lo, hi - fn);
    hf->SetBinContent(b, fn), hf->SetBinError(b, sqrt(st * st + sys * sys));
    hlo->SetBinContent(b, lo), hhi->SetBinContent(b, hi);
    hns->SetBinContent(b, f0), hkl->SetBinContent(b, fl), hkh->SetBinContent(b, fh), hpur->SetBinContent(b, pur);
    for (int j = 1; j <= nn; j++) hB->SetBinContent(b, j, std::max(0., hB0->GetBinContent(b, j) - (collSub ? hCN->GetBinContent(b, j) : 0)));
    printf("  %2.0f-%2.0f  %8.0f  %10.0f   %5.3f  %10.0f   %6.3f     | %.3f  [%.3f, %.3f]   %.3f   %.3f  | %.3f\n", ed[b - 1], ed[b],
           hD->Integral(b, b, 1, nn), nraw, hR->GetBinContent(b), ncoll, pur, fn, lo, hi, fl, fh, f0);
  }
  fo.cd();
  for (TObject * o : std::vector<TObject *>{hD, hS, hB0, hB, hCN, hDV, hR, hf, hlo, hhi, hns, hkl, hkh, hpur}) o->Write();
  TParameter<int>("coll_sub", collSub).Write();
  TNamed("info", "NPB template fit of p+p region-A clusters, no-vertex template minus expected collision clusters; see pp_bkg_npbfit.C").Write();
  fo.Close();
  printf("pp_bkg_npbfit: wrote %s/ppbkg_pp.root\n", hd.Data());
}
