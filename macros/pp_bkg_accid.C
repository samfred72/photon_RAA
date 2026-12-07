// pp_bkg_accid.C: p+p non-collision background that enters the analysis sample through an ACCIDENTAL MBD vertex
// (an unrelated collision in the same crossing), and the photon-event vertex efficiency used with it.
//
// Sample: bit 30 "Photon 4 GeV" scaled (no MBD requirement) events of keep/hadded/pp_data.root; clusters with
// |eta| < 0.7 and NPB > 0.5 (as histmaker.C), in the analysis bins (10,12,...,28,32 GeV).
//   a, a10  = P(event has a vertex), P(|vz| < 10 cm) for clearly non-collision clusters (NPB < 0.1): accidental rate
//   epsC    = P(vertex | photon collision) from PYTHIA (hists/mbdeff_pp.root "sim_vtx", mbd_eff_pp.C; vs truth photon
//             pT, 14-32 GeV; the 14-16 value is used below 14 GeV)
//   N, Nv   = NPB > 0.5 clusters in all events / in events with a vertex;  two components C + B = N, C*epsC + B*a = Nv
//   background in the analysis sample (|vz| < 10):  B * a10
//   f_bkg   = B*a10 / N10 (all ABCD regions)                         -> nominal correction S_pp -> S_pp * (1 - f_bkg)
//   f_bkgA  = B*a10*rA / N10_A, rA = region-A fraction of NPB<0.1 clusters in |vz|<10 events (iabcd is only filled
//             in vertex events) -> variation
// Errors of f_bkg: statistical (binomial of a, a10; Poisson of N, Nv) and epsC +- 0.05 in quadrature.
// Output: hists/ppbkg_accid_pp.root (cross-check of pp_bkg_npbfit.C): hf_bkg, hf_bkgA, ha, ha10, hrA_bkg, hrA_sig, heps_vtx (bins = analysis bins).
// Usage: root -b -q pp_bkg_accid.C
void pp_bkg_accid(double dEps = 0.05) {
  const TString macrodir = gSystem->DirName(gSystem->GetFromPipe("readlink -f " + TString(__FILE__)));
  const TString hd = TString(gSystem->DirName(macrodir)) + "/hists";
  const double ed[] = {10, 12, 14, 16, 18, 20, 22, 24, 26, 28, 32};
  const int nb = 10;
  // PYTHIA vertex efficiency
  TFile fm(hd + "/mbdeff_pp.root");
  TGraphAsymmErrors * gs = (TGraphAsymmErrors *)fm.Get("sim_vtx");
  if (!gs) { printf("pp_bkg_accid: no sim_vtx in mbdeff_pp.root (run mbd_eff_pp.C)\n"); return; }
  double epsC[nb], epsCe[nb];
  for (int b = 0; b < nb; b++) {
    const double x = std::max(0.5 * (ed[b] + ed[b + 1]), 15.);
    int best = 0;
    for (int i = 0; i < gs->GetN(); i++) if (fabs(gs->GetPointX(i) - x) < fabs(gs->GetPointX(best) - x)) best = i;
    epsC[b] = gs->GetPointY(best), epsCe[b] = std::max(gs->GetErrorYlow(best), gs->GetErrorYhigh(best));
  }
  TFile f("/sphenix/tg/tg01/jets/samfred/photon_raa/keep/hadded/pp_data.root");
  TTree * t = (TTree *)f.Get("skimTree");
  bool sc[64] = {0};
  float vz = 0;
  std::vector<float> * pt = nullptr, * eta = nullptr, * npb = nullptr;
  std::vector<int> * iabcd = nullptr;
  t->SetBranchStatus("*", 0);
  for (auto b : {"ScaledTriggerVector", "mbd_vz", "cluster_pt", "cluster_eta", "cluster_npb", "cluster_iabcd"}) t->SetBranchStatus(b, 1);
  t->SetBranchAddress("ScaledTriggerVector", sc), t->SetBranchAddress("mbd_vz", &vz);
  t->SetBranchAddress("cluster_pt", &pt), t->SetBranchAddress("cluster_eta", &eta), t->SetBranchAddress("cluster_npb", &npb);
  t->SetBranchAddress("cluster_iabcd", &iabcd);
  double nB[nb] = {}, nBv[nb] = {}, nBv10[nb] = {}, nBv10A[nb] = {}, N[nb] = {}, Nv[nb] = {}, N10[nb] = {}, N10A[nb] = {};
  for (Long64_t i = 0; i < t->GetEntries(); i++) {
    t->GetEntry(i);
    if (!sc[30]) continue;
    const bool V = std::isfinite(vz), V10 = V && fabs(vz) < 10;
    for (size_t k = 0; k < pt->size(); k++) {
      if (fabs(eta->at(k)) > 0.7) continue;
      int b = -1;
      for (int j = 0; j < nb; j++) if (pt->at(k) >= ed[j] && pt->at(k) < ed[j + 1]) b = j;
      if (b < 0) continue;
      const double s = npb->at(k);
      const int r = (V && k < iabcd->size()) ? iabcd->at(k) : -1;
      if (s >= 0 && s < 0.1) { nB[b]++, nBv[b] += V, nBv10[b] += V10; if (V10 && r >= 0) nBv10A[b] += (r == 0); }
      if (s > 0.5) { N[b]++, Nv[b] += V; if (V10 && r >= 0) N10[b]++, N10A[b] += (r == 0); }
    }
  }
  TFile fo(hd + "/ppbkg_accid_pp.root", "RECREATE");
  auto mk = [&](const char * n, const char * yt) { return new TH1D(n, TString(";cluster #it{p}_{T} [GeV];") + yt, nb, ed); };
  TH1D * hf = mk("hf_bkg", "accidental-vertex background fraction (all regions)"), * hfA = mk("hf_bkgA", "accidental-vertex background fraction (region A)");
  TH1D * ha = mk("ha", "P(vertex | NPB < 0.1 cluster)"), * ha10 = mk("ha10", "P(|z_{vtx}| < 10 cm | NPB < 0.1 cluster)");
  TH1D * hrB = mk("hrA_bkg", "region-A fraction, NPB < 0.1 clusters"), * hrS = mk("hrA_sig", "region-A fraction, NPB > 0.5 clusters");
  TH1D * hev = mk("heps_vtx", "P(vertex | photon event), PYTHIA");
  auto fbkg = [&](int b, double eC, double a, double a10, double n, double nv) {
    const double B = std::max(0., (eC * n - nv) / (eC - a));
    return std::min(B * a10 / N10[b], 1.);
  };
  printf("pp_bkg_accid: per analysis bin (clusters |eta|<0.7; analysis sample = NPB>0.5, |vz|<10, region != -1)\n");
  printf("  pT      a(vtx)  a10     epsC   N(NPB>0.5)  N10     f_bkg            rA(bkg) rA(sig)  f_bkgA\n");
  for (int b = 0; b < nb; b++) {
    if (!(nB[b] > 0) || !(N10[b] > 0)) continue;
    const double a = nBv[b] / nB[b], a10 = nBv10[b] / nB[b];
    const double f0 = fbkg(b, epsC[b], a, a10, N[b], Nv[b]);
    // errors: epsC +- dEps, a/a10 binomial, N/Nv Poisson (Nv binomial in N)
    const double ea = sqrt(a * (1 - a) / nB[b]), ea10 = sqrt(a10 * (1 - a10) / nB[b]), env = sqrt(Nv[b] * (1 - Nv[b] / N[b]));
    double e2 = 0;
    for (double d : {+1., -1.}) {
      e2 += 0.5 * pow(fbkg(b, epsC[b] + d * dEps, a, a10, N[b], Nv[b]) - f0, 2);
      e2 += 0.5 * pow(fbkg(b, epsC[b], a + d * ea, a10, N[b], Nv[b]) - f0, 2);
      e2 += 0.5 * pow(fbkg(b, epsC[b], a, a10 + d * ea10, N[b], Nv[b]) - f0, 2);
      e2 += 0.5 * pow(fbkg(b, epsC[b], a, a10, N[b], Nv[b] + d * env) - f0, 2);
    }
    const double rA = nBv10[b] > 0 ? nBv10A[b] / nBv10[b] : 0, rS = N10A[b] / N10[b];
    const double fA = rS > 0 ? std::min(f0 * rA / rS, 1.) : 0;
    hf->SetBinContent(b + 1, f0), hf->SetBinError(b + 1, sqrt(e2));
    hfA->SetBinContent(b + 1, fA), hfA->SetBinError(b + 1, rA > 0 ? sqrt(e2) * rA / rS : 0);
    ha->SetBinContent(b + 1, a), ha->SetBinError(b + 1, ea), ha10->SetBinContent(b + 1, a10), ha10->SetBinError(b + 1, ea10);
    hrB->SetBinContent(b + 1, rA), hrS->SetBinContent(b + 1, rS);
    hev->SetBinContent(b + 1, epsC[b]), hev->SetBinError(b + 1, epsCe[b]);
    printf("  %2.0f-%2.0f   %.4f  %.4f  %.3f  %8.0f  %7.0f   %.3f +- %.3f    %.3f   %.3f   %.3f\n", ed[b], ed[b + 1], a, a10, epsC[b], N[b], N10[b], f0, sqrt(e2), rA, rS, fA);
  }
  fo.Write();
  TNamed("info", "accidental-vertex background of the p+p analysis sample; see pp_bkg_accid.C").Write();
  printf("pp_bkg_accid: wrote %s/ppbkg_accid_pp.root\n", hd.Data());
}
