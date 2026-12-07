// ppg12_compare.C: our p+p isolated-photon cross section (hists/raa.root "xsec_pp", |eta| < 0.7) vs PPG12
// (sPH-ppg-2024-012 analysis note, version 5, 21 Sep 2026, Figure 54), as d2sigma/(deta dE_T) in pb/GeV.
//   ours:  dsigma/dpT [mb/GeV] * 1e9 / 1.4 (Delta eta of |eta| < 0.7); same 2-GeV bins; bin-by-bin, not unfolded.
//   JETPHOX (CT18NLO, mu = E_T, BFG II): Table 9 of the note (exact numbers).
//   PPG12 data: the note gives no table of the measured values, so they are JETPHOX(Table 9) / (JETPHOX/Data) with
//     the ratio read off the middle panel of Figure 54 (+-0.02 reading precision); stat. and sys. (shaded band)
//     read off the same figure -> APPROXIMATE (~3-5% on the values).
// Output: hists/ppg12_compare.root: g_ours, g_ours_sys, g_ppg12, g_ppg12_sys, g_jetphox, r_ours_ppg12 (stat: ours and
//   PPG12 stat. in quadrature), r_ours_jetphox, TNamed info.
// Usage: root -b -q ppg12_compare.C
void ppg12_compare() {
  const TString macrodir = gSystem->DirName(gSystem->GetFromPipe("readlink -f " + TString(__FILE__)));
  const TString hd = TString(gSystem->DirName(macrodir)) + "/hists";
  const int n = 9;
  const double lo[n] = {12, 14, 16, 18, 20, 22, 24, 26, 28}, hi[n] = {14, 16, 18, 20, 22, 24, 26, 28, 32};
  const double jet[n] = {220.1, 97.57, 44.71, 21.17, 10.64, 5.672, 2.99, 1.646, 0.7097};      // Table 9, pb/GeV
  const double jOverD[n] = {1.04, 0.98, 0.95, 0.92, 0.93, 0.89, 0.86, 0.96, 0.97};             // Fig. 54 middle panel
  const double dStat[n] = {0.005, 0.01, 0.015, 0.02, 0.03, 0.04, 0.06, 0.08, 0.10};            // Fig. 54, relative
  const double dSysLo[n] = {0.16, 0.14, 0.14, 0.14, 0.14, 0.18, 0.18, 0.20, 0.20};             // Fig. 54 band, relative
  const double dSysHi[n] = {0.18, 0.17, 0.17, 0.17, 0.17, 0.20, 0.20, 0.25, 0.25};
  TFile fr(hd + "/raa.root");
  auto * xs = (TGraphAsymmErrors *)fr.Get("xsec_pp"), * xss = (TGraphAsymmErrors *)fr.Get("xsec_pp_sys");
  if (!xs || !xss) { printf("ppg12_compare: no xsec_pp in raa.root (run compute_raa.C)\n"); return; }
  const double deta = 1.4, mb2pb = 1e9;
  TGraphAsymmErrors * gO = new TGraphAsymmErrors(), * gOs = new TGraphAsymmErrors(), * gP = new TGraphAsymmErrors(), * gPs = new TGraphAsymmErrors();
  TGraphAsymmErrors * gJ = new TGraphAsymmErrors(), * rP = new TGraphAsymmErrors(), * rJ = new TGraphAsymmErrors();
  printf("ppg12_compare: d2sigma/(deta dE_T) [pb/GeV], |eta| < 0.7\n  bin       ours (stat)            PPG12 (approx)   JETPHOX   ours/PPG12      ours/JETPHOX\n");
  for (int i = 0; i < n; i++) {
    const double xc = 0.5 * (lo[i] + hi[i]), hw = 0.5 * (hi[i] - lo[i]);
    const double pd = jet[i] / jOverD[i];
    gP->SetPoint(i, xc, pd), gP->SetPointError(i, 0, 0, pd * dStat[i], pd * dStat[i]);
    gPs->SetPoint(i, xc, pd), gPs->SetPointError(i, hw, hw, pd * dSysLo[i], pd * dSysHi[i]);
    gJ->SetPoint(i, xc, jet[i]), gJ->SetPointError(i, hw, hw, 0, 0);
    int j = -1;
    for (int k = 0; k < xs->GetN(); k++) if (fabs(xs->GetPointX(k) - xc) < 0.01) j = k;
    if (j < 0) { printf("  %2.0f-%2.0f  (no point of ours)\n", lo[i], hi[i]); continue; }
    const double y = xs->GetPointY(j) * mb2pb / deta, el = xs->GetErrorYlow(j) * mb2pb / deta, eh = xs->GetErrorYhigh(j) * mb2pb / deta;
    const double es = xss->GetErrorYhigh(j) * mb2pb / deta;
    const int m = gO->GetN();
    gO->SetPoint(m, xc, y), gO->SetPointError(m, 0, 0, el, eh);
    gOs->SetPoint(m, xc, y), gOs->SetPointError(m, hw, hw, es, es);
    const double r = y / pd, rl = r * sqrt(pow(el / y, 2) + pow(dStat[i], 2)), rh = r * sqrt(pow(eh / y, 2) + pow(dStat[i], 2));
    rP->SetPoint(m, xc, r), rP->SetPointError(m, 0, 0, rl, rh);
    const double q = y / jet[i];
    rJ->SetPoint(m, xc, q), rJ->SetPointError(m, 0, 0, q * el / y, q * eh / y);
    printf("  %2.0f-%2.0f  %8.4g -%.2g/+%.2g   %8.4g        %8.4g   %.3f -%.3f/+%.3f   %.3f\n", lo[i], hi[i], y, el, eh, pd, jet[i], r, rl, rh, q);
  }
  TFile fo(hd + "/ppg12_compare.root", "RECREATE");
  gO->Write("g_ours"), gOs->Write("g_ours_sys"), gP->Write("g_ppg12"), gPs->Write("g_ppg12_sys"), gJ->Write("g_jetphox");
  rP->Write("r_ours_ppg12"), rJ->Write("r_ours_jetphox");
  TNamed("info", "PPG12 data = JETPHOX (note Table 9) / (JETPHOX/Data read off Fig. 54), approximate; see ppg12_compare.C").Write();
  fo.Close();
  printf("ppg12_compare: wrote %s/ppg12_compare.root\n", hd.Data());
}
