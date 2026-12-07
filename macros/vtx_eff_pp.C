// vtx_eff_pp.C: p+p MBD-vertex efficiency of photon events, PPG12 definition (note Sec. 4.4):
//   eps_vtx(pT) = fraction of truth signal photons (|eta| < 0.7, truth iso < 4 GeV, truth pT bin) whose event has a
//                 reconstructed MBD vertex with |z_reco| < 60 cm; denominator at all truth z.
// It depends on the luminous-region shape, which PYTHIA does not model (generated sigma_z ~ 65 cm), so the truth
// vertex is reweighted to data per running period with PPG12's data-driven iterative method (note Sec. 18):
//   - periods: 0 mrad (runs 47289-51273, DI fraction f_d = 0.224) and 1.5 mrad (51274-53864, f_d = 0.079);
//   - weight w(z) on 5 cm truth bins in [-200, 200]; single-interaction (SI) events get w(z_h), double-interaction (DI)
//     events w(z_h) w(z_mb);
//   - seed w0 = N(0, sigma_data)/N(0, sigma_gen), sigma_gen = RMS of the SI truth z, sigma_data = Gaussian-fit width of the
//     data reco z inside the window (not its RMS: data has no vertex beyond 60 cm, so the RMS is truncated);
//   - iteration: mixed-MC reco z M = (1 - f_d) SI + f_d DI (each per generated event) is compared with data D in the
//     closure window |z_reco| < 60 cm (data has no vertex beyond it); w(z) *= smooth(D/M)^0.5 (clipped to [0.5, 2]) at
//     the truth bin z = z_reco, edge-clamped outside the window; <w(z_h)> = 1 over SI after each step; nIter steps.
//   Reco z of data and MC: events with a leading |eta| < 0.7, NPB > 0.5 cluster in region A with 10 <= pT < 32 GeV
//   (data: bit 30 scaled).
// eps per period = (1 - f_d) eps_SI + f_d eps_DI; the result is the luminosity-weighted mean over the two periods
// (per-run L_invmb from hists/norm_pp.root, make_norm.C).
// Samples (each in its leading-truth-photon window, as histmaker.C, so no cross-section weights are needed):
//   photonjet5 [0, 14), photonjet10 [14, 22), photonjet20 [22, inf) GeV, SI (pp_photon_sim) and DI (pp_photon_di);
//   they need the truth_vz / truth_mbvz branches (skim_keep.cc from 2026-12-03).
// Output hists/vtxeff_pp.root:
//   eps_vtx          nominal, analysis cluster-pT bins; error = stat (+) sys: seed-only, PPG12-sigma seed, f_d x0.5/x1.5
//                    (largest |deviation| of each group, in quadrature)
//   eps_vtx_stat, eps_vtx_seed, eps_vtx_sigppg12, eps_vtx_fdlo, eps_vtx_fdhi, eps_vtx_p0, eps_vtx_p1 (per period),
//   eps_vtx_unw60 (unweighted, |z_reco| < 60), eps_vtx_unwany (unweighted, any vertex: the old mbd_eff_pp.C quantity)
//   w_z_p<p> (truth weight), hz_data_p<p>, hz_mc_p<p> (reweighted), hz_mc0_p<p> (unweighted) reco z (unit area in window)
//   TParameters L_p<p> [pb^-1], fd_p<p>, sigma_gen, sigma_data_p<p>
// Usage: root -b -q vtx_eff_pp.C            (or 'vtx_eff_pp.C("<hadded dir>", nIter)')

namespace vef {
const int nz = 80;
const double zlo = -200, zhi = 200, zwin = 60;
const int npt = 10;
const double ptb[npt + 1] = {10, 12, 14, 16, 18, 20, 22, 24, 26, 28, 32};
const int runLo[2] = {47289, 51274}, runHi[2] = {51273, 53864};
const double fdNom[2] = {0.224, 0.079};
const double sigPPG12[2] = {54., 22.};  // PPG12 luminous-region sigma_z (note Sec. 2), seed variation
const char * perName[2] = {"0 mrad", "1.5 mrad"};
struct Ev {
  float zt, zmb, zr;
  bool di, recoA;
  std::vector<float> spt;  // truth signal photon pT in [10, 32)
};
int zbin(double z) { return std::clamp((int)std::floor((z - zlo) / (zhi - zlo) * nz), 0, nz - 1); }
double zcen(int b) { return zlo + (b + 0.5) * (zhi - zlo) / nz; }
int ptbin(double pt) {
  for (int i = 0; i < npt; i++) if (pt >= ptb[i] && pt < ptb[i + 1]) return i;
  return -1;
}
// leading |eta| < 0.7, NPB > 0.5 cluster in region A with 10 <= pT < 32
bool leadRegionA(const std::vector<float> * pt, const std::vector<float> * eta, const std::vector<float> * npb, const std::vector<int> * iabcd) {
  int il = -1;
  for (size_t k = 0; k < pt->size(); k++)
    if (fabs(eta->at(k)) < 0.7 && npb->at(k) > 0.5 && (il < 0 || pt->at(k) > pt->at(il))) il = k;
  return il >= 0 && pt->at(il) >= 10 && pt->at(il) < 32 && il < (int)iabcd->size() && iabcd->at(il) == 0;
}
}  // namespace vef

void vtx_eff_pp(TString H = "/sphenix/tg/tg01/jets/samfred/photon_raa/keep/hadded", int nIter = 30) {
  using namespace vef;
  const TString base = gSystem->DirName(gSystem->DirName(gSystem->GetFromPipe("readlink -f " + TString(__FILE__))));
  const TString hd = base + "/hists";

  // ---- data: reco z per period; luminosity per period ----
  TH1D * hD[2];
  for (int p = 0; p < 2; p++) hD[p] = new TH1D(Form("hz_data_p%d", p), Form("data %s;#it{z}_{reco} [cm];", perName[p]), nz, zlo, zhi);
  {
    TFile f(H + "/pp_data.root");
    TTree * t = f.IsZombie() ? nullptr : (TTree *)f.Get("skimTree");
    if (!t) { printf("vtx_eff_pp: no %s/pp_data.root skimTree\n", H.Data()); return; }
    bool sc[64] = {0};
    int run = 0;
    float vz = 0;
    std::vector<float> * pt = nullptr, * eta = nullptr, * npb = nullptr;
    std::vector<int> * iabcd = nullptr;
    t->SetBranchStatus("*", 0);
    for (auto b : {"RunNumber", "ScaledTriggerVector", "mbd_vz", "cluster_pt", "cluster_eta", "cluster_npb", "cluster_iabcd"}) t->SetBranchStatus(b, 1);
    t->SetBranchAddress("RunNumber", &run), t->SetBranchAddress("ScaledTriggerVector", sc), t->SetBranchAddress("mbd_vz", &vz);
    t->SetBranchAddress("cluster_pt", &pt), t->SetBranchAddress("cluster_eta", &eta), t->SetBranchAddress("cluster_npb", &npb);
    t->SetBranchAddress("cluster_iabcd", &iabcd);
    long nOut = 0;
    for (Long64_t i = 0; i < t->GetEntries(); i++) {
      t->GetEntry(i);
      if (!sc[30] || !(fabs(vz) < zwin) || !leadRegionA(pt, eta, npb, iabcd)) continue;
      const int p = run >= runLo[0] && run <= runHi[0] ? 0 : run >= runLo[1] && run <= runHi[1] ? 1 : -1;
      if (p < 0) { ++nOut; continue; }
      hD[p]->Fill(vz);
    }
    printf("vtx_eff_pp: data reco z: %.0f (0 mrad), %.0f (1.5 mrad) events; %ld outside both run ranges\n",
           hD[0]->GetEntries(), hD[1]->GetEntries(), nOut);
  }
  double Lp[2] = {0, 0};
  {
    TFile f(hd + "/norm_pp.root");
    TTree * t = f.IsZombie() ? nullptr : (TTree *)f.Get("runs");
    if (!t) { printf("vtx_eff_pp: no runs tree in hists/norm_pp.root (make_norm.C)\n"); return; }
    int run = 0;
    double L = 0;
    t->SetBranchAddress("run", &run), t->SetBranchAddress("L_invmb", &L);
    for (Long64_t i = 0; i < t->GetEntries(); i++) {
      t->GetEntry(i);
      for (int p = 0; p < 2; p++) if (run >= runLo[p] && run <= runHi[p] && L > 0) Lp[p] += L * 1e-9;  // mb^-1 -> pb^-1
    }
    printf("vtx_eff_pp: L = %.2f pb^-1 (0 mrad), %.2f pb^-1 (1.5 mrad)\n", Lp[0], Lp[1]);
  }

  // ---- MC events ----
  std::vector<Ev> ev;
  struct Sample { const char * file; double lo, hi; bool di; };
  const Sample samples[6] = {{"pp_photon_sim/run28_photonjet5", 0, 14, false}, {"pp_photon_sim/run28_photonjet10", 14, 22, false},
                             {"pp_photon_sim/run28_photonjet20", 22, 1e30, false}, {"pp_photon_di/run28_photonjet5_double", 0, 14, true},
                             {"pp_photon_di/run28_photonjet10_double", 14, 22, true}, {"pp_photon_di/run28_photonjet20_double", 22, 1e30, true}};
  for (const Sample & s : samples) {
    TFile f(H + "/" + s.file + ".root");
    TTree * t = f.IsZombie() ? nullptr : (TTree *)f.Get("skimTree");
    if (!t || !t->GetBranch("truth_vz") || (s.di && !t->GetBranch("truth_mbvz"))) {
      printf("vtx_eff_pp: %s missing or without truth_vz/truth_mbvz (re-skim with the current skim_keep): skipped\n", s.file);
      continue;
    }
    float vz = 0, tvz = 0, tmb = 0;
    std::vector<float> * pt = nullptr, * eta = nullptr, * npb = nullptr, * tpt = nullptr, * teta = nullptr, * tiso = nullptr;
    std::vector<int> * iabcd = nullptr;
    t->SetBranchStatus("*", 0);
    for (auto b : {"mbd_vz", "truth_vz", "cluster_pt", "cluster_eta", "cluster_npb", "cluster_iabcd", "truth_photon_pt",
                   "truth_photon_eta", "truth_photon_iso"}) t->SetBranchStatus(b, 1);
    t->SetBranchAddress("mbd_vz", &vz), t->SetBranchAddress("truth_vz", &tvz);
    if (s.di) t->SetBranchStatus("truth_mbvz", 1), t->SetBranchAddress("truth_mbvz", &tmb);
    t->SetBranchAddress("cluster_pt", &pt), t->SetBranchAddress("cluster_eta", &eta), t->SetBranchAddress("cluster_npb", &npb);
    t->SetBranchAddress("cluster_iabcd", &iabcd), t->SetBranchAddress("truth_photon_pt", &tpt);
    t->SetBranchAddress("truth_photon_eta", &teta), t->SetBranchAddress("truth_photon_iso", &tiso);
    long nIn = 0;
    for (Long64_t i = 0; i < t->GetEntries(); i++) {
      t->GetEntry(i);
      float lead = 0;
      for (size_t k = 0; k < tpt->size(); k++) if (fabs(teta->at(k)) < 1.5 && tpt->at(k) > lead) lead = tpt->at(k);
      if (!(lead >= s.lo && lead < s.hi) || !std::isfinite(tvz)) continue;
      Ev e;
      e.zt = tvz, e.zmb = s.di ? tmb : NAN, e.zr = vz, e.di = s.di;
      e.recoA = fabs(vz) < zwin && leadRegionA(pt, eta, npb, iabcd);
      for (size_t k = 0; k < tpt->size(); k++)
        if (fabs(teta->at(k)) < 0.7 && tiso->at(k) < 4 && ptbin(tpt->at(k)) >= 0) e.spt.push_back(tpt->at(k));
      if (s.di && !std::isfinite(e.zmb)) continue;
      ev.push_back(e), ++nIn;
    }
    printf("vtx_eff_pp: %-40s %8ld events in window\n", s.file, nIn);
  }
  long nSI = 0, nDI = 0;
  double s1 = 0, s2 = 0;
  for (const Ev & e : ev) {
    if (e.di) { ++nDI; continue; }
    ++nSI, s1 += e.zt, s2 += e.zt * e.zt;
  }
  if (nSI == 0 || nDI == 0) { printf("vtx_eff_pp: need both SI and DI events (%ld, %ld)\n", nSI, nDI); return; }
  const double sigGen = sqrt(s2 / nSI - pow(s1 / nSI, 2));

  // ---- weights per period ----
  const int jlo = zbin(-zwin + 1e-6), jhi = zbin(zwin - 1e-6);  // closure-window truth/reco bins
  auto weightOf = [&](const Ev & e, const std::vector<double> & w) { return e.di ? w[zbin(e.zt)] * w[zbin(e.zmb)] : w[zbin(e.zt)]; };
  // mixed-MC reco z (unit area in window): per generated event in each pool, blended at f_d
  auto mcReco = [&](const std::vector<double> & w, double fd, const char * name) {
    TH1D * hs = new TH1D("hs_tmp", "", nz, zlo, zhi), * hdd = new TH1D("hd_tmp", "", nz, zlo, zhi);
    double ns = 0, nd = 0;
    for (const Ev & e : ev) {
      const double x = weightOf(e, w);
      (e.di ? nd : ns) += x;
      if (e.recoA) (e.di ? hdd : hs)->Fill(e.zr, x);
    }
    TH1D * m = new TH1D(name, ";#it{z}_{reco} [cm];", nz, zlo, zhi);
    m->Add(hs, hdd, (1 - fd) / ns, fd / nd);
    delete hs, delete hdd;
    m->Scale(1. / m->Integral(jlo + 1, jhi + 1));
    return m;
  };
  double sigFit[2];
  for (int p = 0; p < 2; p++) {
    TH1D * c = (TH1D *)hD[p]->Clone("fit_tmp");
    c->Fit("gaus", "Q0", "", -zwin, zwin);
    sigFit[p] = fabs(c->GetFunction("gaus")->GetParameter(2));
    delete c;
  }
  auto deriveW = [&](int p, double fd, int niter, TH1D ** hMfinal, double sigSeed = -1) {
    const double sigD = sigSeed > 0 ? sigSeed : sigFit[p];
    std::vector<double> w(nz);
    for (int j = 0; j < nz; j++) w[j] = TMath::Gaus(zcen(j), 0, sigD, true) / TMath::Gaus(zcen(j), 0, sigGen, true);
    TH1D * d = (TH1D *)hD[p]->Clone("d_tmp");
    d->Scale(1. / d->Integral(jlo + 1, jhi + 1));
    auto renorm = [&]() {
      double sw = 0;
      long n = 0;
      for (const Ev & e : ev) if (!e.di) sw += w[zbin(e.zt)], ++n;
      for (double & x : w) x *= n / sw;
    };
    renorm();
    for (int it = 0; it < niter; it++) {
      TH1D * m = mcReco(w, fd, "m_tmp");
      std::vector<double> r(nz, 1.);
      for (int j = jlo; j <= jhi; j++) r[j] = m->GetBinContent(j + 1) > 0 ? d->GetBinContent(j + 1) / m->GetBinContent(j + 1) : 1.;
      std::vector<double> rs = r;  // 1-bin Gaussian smoothing (weights 1/4, 1/2, 1/4) inside the window
      for (int j = jlo; j <= jhi; j++) rs[j] = 0.25 * r[std::max(j - 1, jlo)] + 0.5 * r[j] + 0.25 * r[std::min(j + 1, jhi)];
      for (int j = 0; j < nz; j++) {
        const int jj = std::clamp(j, jlo, jhi);  // edge clamp
        w[j] *= std::clamp(pow(std::max(rs[jj], 1e-6), 0.5), 0.5, 2.);
      }
      renorm();
      delete m;
    }
    if (hMfinal) *hMfinal = mcReco(w, fd, Form("hz_mc_p%d", p));
    delete d;
    return w;
  };
  // efficiency per pT bin for weights w (w empty: unweighted) and f_d; anyVtx: any reco vertex instead of |z_reco| < 60
  auto eff = [&](const std::vector<double> & w, double fd, bool anyVtx, std::vector<double> & e, std::vector<double> & err) {
    std::vector<double> num[2], den[2], den2[2];
    for (int q = 0; q < 2; q++) num[q].assign(npt, 0), den[q].assign(npt, 0), den2[q].assign(npt, 0);
    for (const Ev & x : ev) {
      const double ww = w.empty() ? 1. : weightOf(x, w);
      const bool pass = anyVtx ? std::isfinite(x.zr) : fabs(x.zr) < zwin;
      for (float pt : x.spt) {
        const int b = ptbin(pt);
        den[x.di][b] += ww, den2[x.di][b] += ww * ww;
        if (pass) num[x.di][b] += ww;
      }
    }
    e.assign(npt, 0), err.assign(npt, 0);
    for (int b = 0; b < npt; b++) {
      double v = 0, var = 0;
      for (int q = 0; q < 2; q++) {
        if (!(den[q][b] > 0)) continue;
        const double eq = num[q][b] / den[q][b], neff = den[q][b] * den[q][b] / den2[q][b], fq = q ? fd : 1 - fd;
        v += fq * eq, var += fq * fq * eq * (1 - eq) / neff;
      }
      e[b] = v, err[b] = sqrt(var);
    }
  };

  TFile fo(hd + "/vtxeff_pp.root", "RECREATE");
  auto hist = [&](const char * name, const char * title) {
    TH1D * h = new TH1D(name, Form("%s;#it{p}_{T} [GeV];#varepsilon_{vtx}", title), npt, ptb);
    return h;
  };
  TH1D * hNom = hist("eps_vtx", "MBD vertex |z| < 60 cm, truth-vertex reweighted, L-weighted periods");
  TH1D * hStat = hist("eps_vtx_stat", "nominal, stat. error only");
  TH1D * hSeed = hist("eps_vtx_seed", "seed weight only (no iteration)");
  TH1D * hSigP = hist("eps_vtx_sigppg12", "seed width = PPG12 #sigma_{z}");
  TH1D * hLo = hist("eps_vtx_fdlo", "f_{d} x 0.5"), * hHi = hist("eps_vtx_fdhi", "f_{d} x 1.5");
  TH1D * hPer[2] = {hist("eps_vtx_p0", "0 mrad"), hist("eps_vtx_p1", "1.5 mrad")};
  TH1D * hU60 = hist("eps_vtx_unw60", "unweighted, |z_{reco}| < 60 cm"), * hUany = hist("eps_vtx_unwany", "unweighted, any vertex");
  const double Ltot = Lp[0] + Lp[1];
  if (!(Ltot > 0)) { printf("vtx_eff_pp: no luminosity in either period\n"); return; }
  std::vector<double> nomV(npt, 0), nomE2(npt, 0), seedV(npt, 0), sigV(npt, 0), loV(npt, 0), hiV(npt, 0), e, er;
  std::vector<double> none;
  for (int p = 0; p < 2; p++) {
    const double fL = Lp[p] / Ltot;
    TH1D * hM = nullptr;
    const std::vector<double> w = deriveW(p, fdNom[p], nIter, &hM);
    eff(w, fdNom[p], false, e, er);
    for (int b = 0; b < npt; b++) nomV[b] += fL * e[b], nomE2[b] += pow(fL * er[b], 2), hPer[p]->SetBinContent(b + 1, e[b]), hPer[p]->SetBinError(b + 1, er[b]);
    const std::vector<double> w0 = deriveW(p, fdNom[p], 0, nullptr);
    eff(w0, fdNom[p], false, e, er);
    for (int b = 0; b < npt; b++) seedV[b] += fL * e[b];
    const std::vector<double> wsp = deriveW(p, fdNom[p], nIter, nullptr, sigPPG12[p]);
    eff(wsp, fdNom[p], false, e, er);
    for (int b = 0; b < npt; b++) sigV[b] += fL * e[b];
    const std::vector<double> wl = deriveW(p, 0.5 * fdNom[p], nIter, nullptr);
    eff(wl, 0.5 * fdNom[p], false, e, er);
    for (int b = 0; b < npt; b++) loV[b] += fL * e[b];
    const std::vector<double> wh = deriveW(p, 1.5 * fdNom[p], nIter, nullptr);
    eff(wh, 1.5 * fdNom[p], false, e, er);
    for (int b = 0; b < npt; b++) hiV[b] += fL * e[b];
    // diagnostics
    TH1D * hw = new TH1D(Form("w_z_p%d", p), Form("truth-vertex weight, %s;#it{z}_{truth} [cm];w(z)", perName[p]), nz, zlo, zhi);
    for (int j = 0; j < nz; j++) hw->SetBinContent(j + 1, w[j]);
    std::vector<double> ones(nz, 1.);
    TH1D * hM0 = mcReco(ones, fdNom[p], Form("hz_mc0_p%d", p));
    hD[p]->Scale(1. / hD[p]->Integral(jlo + 1, jhi + 1));
    fo.cd();
    hw->Write(), hD[p]->Write(), hM->Write(), hM0->Write(), hPer[p]->Write();
    TParameter<double>(Form("L_p%d", p), Lp[p]).Write();
    TParameter<double>(Form("fd_p%d", p), fdNom[p]).Write();
    TParameter<double>(Form("sigma_data_p%d", p), sigFit[p]).Write();
  }
  eff(none, 0.15, false, e, er);
  for (int b = 0; b < npt; b++) hU60->SetBinContent(b + 1, e[b]), hU60->SetBinError(b + 1, er[b]);
  eff(none, 0.15, true, e, er);
  for (int b = 0; b < npt; b++) hUany->SetBinContent(b + 1, e[b]), hUany->SetBinError(b + 1, er[b]);
  printf("vtx_eff_pp: sigma_gen = %.1f cm; data Gaussian-fit sigma in |z| < 60: %.1f (0 mrad), %.1f (1.5 mrad) cm (PPG12: 54, 22)\n",
         sigGen, sigFit[0], sigFit[1]);
  printf("  pT       eps_vtx  stat    sys    | 0 mrad  1.5 mrad | seed    sigPPG12 fd x0.5  fd x1.5 | unweighted |z|<60, any vtx\n");
  for (int b = 0; b < npt; b++) {
    const double sys = sqrt(pow(std::max(fabs(seedV[b] - nomV[b]), fabs(sigV[b] - nomV[b])), 2) +
                            pow(std::max(fabs(loV[b] - nomV[b]), fabs(hiV[b] - nomV[b])), 2));
    hNom->SetBinContent(b + 1, nomV[b]), hNom->SetBinError(b + 1, sqrt(nomE2[b] + sys * sys));
    hStat->SetBinContent(b + 1, nomV[b]), hStat->SetBinError(b + 1, sqrt(nomE2[b]));
    hSeed->SetBinContent(b + 1, seedV[b]), hSigP->SetBinContent(b + 1, sigV[b]), hLo->SetBinContent(b + 1, loV[b]), hHi->SetBinContent(b + 1, hiV[b]);
    printf("  %2.0f-%2.0f   %.3f   %.3f   %.3f  | %.3f   %.3f   | %.3f   %.3f    %.3f    %.3f   | %.3f   %.3f\n", ptb[b], ptb[b + 1],
           nomV[b], sqrt(nomE2[b]), sys, hPer[0]->GetBinContent(b + 1), hPer[1]->GetBinContent(b + 1), seedV[b], sigV[b], loV[b], hiV[b],
           hU60->GetBinContent(b + 1), hUany->GetBinContent(b + 1));
  }
  fo.cd();
  for (TH1D * h : {hNom, hStat, hSeed, hSigP, hLo, hHi, hU60, hUany}) h->Write();
  TParameter<double>("sigma_gen", sigGen).Write();
  TNamed("info", "PPG12 MBD-vertex efficiency (|z_reco| < 60, all-z denominator), truth vertex reweighted to data per period; see vtx_eff_pp.C").Write();
  fo.Close();
  printf("vtx_eff_pp: wrote %s/vtxeff_pp.root\n", hd.Data());
}
