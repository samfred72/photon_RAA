// compute_raa.C: corrected Au+Au yields, the p+p cross section and R_AA per centrality class (calculation;
// drawing/draw_raa.C only reads its output).
// Usage: root -b -q 'compute_raa.C(ppMbdSel = -1, normConv = 1, ppBkg = 1, ppVtx = 1)'
// Output: hists/raa.root
//
//   Au+Au per-event yield, class c:  Y(c)   = S_AA(c) / (N_evt(c) * eps_evsel(c) * eps_trig,AA(c) * eps_AA(c))  [GeV^-1]
//   p+p cross section:               sigma  = S_pp * (1 - f_bkg) / (L_eff * eps_trig,pp * eps_pp * eps_vtx,pp
//                                             [* eps_MBD,pp])                                    [mb GeV^-1]
//   N_evt(c): normConv = 1 (nominal) uses the centrality-calibration convention: hNevt (make_norm.C, which divides by
//            eps_trig = fraction of sigma_inel firing bit 14) * eps_trig * 100 / coverage, where coverage = the
//            percentile range populated by bit-14 events at uniform density, from the run-76546 table
//            (mbdcut::coverage(), ~94.6): N_evt(c) = N_MB * F10 * width_c / coverage. normConv = 0: hNevt as is.
//   eps_vtx,pp (ppVtx = 1, nominal): PPG12 MBD-vertex efficiency, P(reco vertex with |z| < 60 | truth signal photon), all-z
//            denominator, PYTHIA truth vertex reweighted to data per running period (hists/vtxeff_pp.root "eps_vtx",
//            vtx_eff_pp.C; its error, stat (+) reweighting/f_d variations, goes to the partial sys).
//            ppVtx = 2: the old unweighted P(any vertex) (mbdeff_pp.root "sim_vtx", mbd_eff_pp.C), which counts
//            simulated vertices beyond 60 cm that data never has (biased high, ~0.77). ppVtx = 0: none.
//   f_bkg (ppBkg = 1): non-collision (accidental-vertex) fraction of the p+p region-A clusters, hists/ppbkg_pp.root
//            "hf_bkgA" (pp_bkg_npbfit.C, NPB-shape template fit); its error goes to the partial sys.
//   R_AA(c) = Y(c) / (T_AA(c) * sigma)
// all for |eta| < 0.7 and |v_z| < 10 cm (Au+Au) / 60 cm (p+p, as PPG12; histmaker.C zcut), in the cluster-pT bins of histmaker.C where the purity solve exists (14-32 GeV).
//
// Inputs (hists/):
//   purity_<sp>.root     S = P_A * N_A per GeV: "signal[_c<k>]" (bootstrap median, 16-84% band = stat. error)
//   norm_auau.root       hNevt (make_norm.C);  norm_pp.root  L_eff_invmb (|v_z| < 60 cm, all-z vertex fraction)
//   trigcorr_<sp>.root   eff[_c<k>] (trigger_corr.C)
//   efficiency (histmaker.C): bin-by-bin, eps(b) = N(truth signal photon matched to a region-A cluster in reco bin b)
//                        / N(truth signal photons with truth pT in bin b): reconstruction, photon ID (tight), isolation
//                        and pT migration together (no regularized unfolding yet; hresp_A is stored for it).
//     p+p:   pp_photon_sim_weighted + pp_photon_di_weighted (the PPG12 SI+DI mixture); the truth count is all-z, so
//            it is multiplied by the simulation's f_z = P(|v_z| < zcut | vertex) (hvtx_sim). eps_pp would then include
//            the vertex-finding efficiency of photon events, but PPG12's w_event is 0 for events without a vertex,
//            so it does not: that factor is eps_vtx,pp above.
//     Au+Au: auau_photon_embedded_weighted (per class).
//   eps_MBD,pp (ppMbdSel >= 0): p+p MBD N&S >= 1 efficiency per analysis bin = live bit 27 "Photon 5 GeV + MBD"
//            / live bit 31 "Photon 5 GeV", leading |eta| < 0.7 cluster, from trig27_31_pp.root (trig27_31_spectra.C)
//            selection s<ppMbdSel>. Binomial error -> partial sys. Default -1 = off: without a vertex requirement the
//            ratio is diluted by non-collision clusters (P(MBD) of NPB < 0.1 clusters is a flat 0.07 = accidentals).
// Also written: TTree "factors", one entry per (class, pT bin) with every factor of R_AA (see the printout).
//   eps_evsel(c): Au+Au MB event-selection efficiency per class (mbd_cut_eff.h, run 76546 fraction of bit-14 events
//            that get a centrality), percentile-width-weighted class average.
// Also R_CP (rcp_c<k>, k = 0-2, relative to 40-80%).
//   T_AA:    macros/taa_auau.txt if it exists (lines "<class index 0-4> <T_AA mb^-1> <error>", '#' comments), else
//            taa_auau.root hTAA (glauber_taa.C).
// Uncertainties: "stat" = the purity bootstrap bands of Au+Au and p+p (asymmetric, in quadrature); "sys" (partial:
// only what is computed so far) = simulation statistics of eps_AA and eps_pp and the trigger-efficiency errors, in
// quadrature; "global" per class = T_AA error (drawn as a box at R_AA = 1). Not included yet: purity/ID/isolation,
// energy scale and resolution, unfolding, eps_trig, luminosity, pileup systematics.
// Output objects: per class k (suffix _c<k>): raa (TGraphAsymmErrors, stat), raa_sys (TGraphAsymmErrors, partial
//   sys, x error = half bin width), yield_auau, yield_auau_sys, eff_auau (TH1D), trig_auau (TH1D), TParameters
//   taa, taa_err, nevt; once: xsec_pp, xsec_pp_sys, eff_pp, trig_pp, TParameter L_eff_invmb, f_z_sim_pp.

#include "centrality.h"
#include <sstream>
#include "mbd_cut_eff.h"

namespace raa {

TH1 * get(TFile * f, const TString & name) {
  TH1 * h = f ? (TH1 *)f->Get(name) : nullptr;
  if (!h) printf("compute_raa: missing %s in %s\n", name.Data(), f ? f->GetName() : "(no file)");
  return h;
}

// bin-by-bin efficiency in the reco bins of hresp (x axis): matched region-A count / truth count in the same pT range
TH1D * efficiency(TH2 * resp, TH1 * truth, double truthScale, const TString & name) {
  const int nb = resp->GetNbinsX();
  TH1D * e = new TH1D(name, ";cluster #it{p}_{T} [GeV];#varepsilon (reco, ID, iso, migration)", nb, resp->GetXaxis()->GetXbins()->GetArray());
  for (int b = 1; b <= nb; b++) {
    double en2 = 0;
    const double n = resp->IntegralAndError(b, b, 0, resp->GetNbinsY() + 1, en2);
    const double lo = resp->GetXaxis()->GetBinLowEdge(b), hi = resp->GetXaxis()->GetBinUpEdge(b);
    double ed = 0;
    const double d = truth->IntegralAndError(truth->FindBin(lo + 1e-3), truth->FindBin(hi - 1e-3), ed) * truthScale;
    ed *= truthScale;
    if (n <= 0 || d <= 0) continue;
    const double eps = n / d;
    e->SetBinContent(b, eps);
    e->SetBinError(b, eps * sqrt(pow(en2 / n, 2) + pow(ed / d, 2)));  // uncorrelated: conservative
  }
  return e;
}

}  // namespace raa

void compute_raa(int ppMbdSel = -1, int normConv = 1, int ppBkg = 1, int ppVtx = 1) {
  using namespace raa;
  const TString macrodir = gSystem->DirName(gSystem->GetFromPipe("readlink -f " + TString(__FILE__)));
  const TString hd = TString(gSystem->DirName(macrodir)) + "/hists";
  auto open = [&](const char * n) {
    TFile * f = TFile::Open(hd + "/" + n, "READ");
    if (!f || f->IsZombie()) { printf("compute_raa: cannot open %s/%s\n", hd.Data(), n); return (TFile *)nullptr; }
    return f;
  };
  TFile *fPurAA = open("purity_auau.root"), *fPurPP = open("purity_pp.root"), *fNormAA = open("norm_auau.root"),
        *fNormPP = open("norm_pp.root"), *fTrigAA = open("trigcorr_auau.root"), *fTrigPP = open("trigcorr_pp.root"),
        *fEffAA = open("auau_photon_embedded_weighted_hists.root"), *fEffPP = open("pp_photon_sim_weighted_hists.root"),
        *fEffPPdi = open("pp_photon_di_weighted_hists.root");
  for (TFile * f : {fPurAA, fPurPP, fNormAA, fNormPP, fTrigAA, fTrigPP, fEffAA, fEffPP, fEffPPdi}) if (!f) return;

  // ---- T_AA ----
  std::vector<double> taa(centrality::nclass, 0), taaErr(centrality::nclass, 0);
  TString taaSource;
  const TString taaTxt = macrodir + "/taa_auau.txt";
  if (!gSystem->AccessPathName(taaTxt)) {
    std::ifstream in(taaTxt.Data());
    for (std::string l; std::getline(in, l);) {
      if (l.empty() || l[0] == '#') continue;
      std::istringstream s(l);
      int k; double t, e;
      if (s >> k >> t >> e && k >= 0 && k < centrality::nclass) taa[k] = t, taaErr[k] = e;
    }
    taaSource = taaTxt;
  } else {
    TFile * fT = open("taa_auau.root");
    TH1 * hT = fT ? get(fT, "hTAA") : nullptr;
    if (!hT) return;
    for (int k = 0; k < centrality::nclass; k++) taa[k] = hT->GetBinContent(k + 1), taaErr[k] = hT->GetBinError(k + 1);
    taaSource = hd + "/taa_auau.root (official Glauber ntuple, glauber_taa.C)";
  }

  // ---- p+p ----
  auto * pL = (TParameter<double> *)fNormPP->Get("L_eff_invmb");
  TH1 * trigPP = get(fTrigPP, "eff");
  TGraphAsymmErrors * sPP = (TGraphAsymmErrors *)fPurPP->Get("signal");
  TH2 * respPP = (TH2 *)get(fEffPP, "hresp_A");
  TH1 * truthPP = get(fEffPP, "htruth_sig");
  TH1 * vtxPP = get(fEffPP, "hvtx_sim");
  TH2 * respPPdi = (TH2 *)get(fEffPPdi, "hresp_A");
  TH1 * truthPPdi = get(fEffPPdi, "htruth_sig");
  TH1 * vtxPPdi = get(fEffPPdi, "hvtx_sim");
  if (!pL || !trigPP || !sPP || !respPP || !truthPP || !vtxPP || !respPPdi || !truthPPdi || !vtxPPdi) {
    printf("compute_raa: p+p inputs incomplete (rerun histmaker.C / add_MC_hists.C / make_norm.C / trigger_corr.C)\n");
    return;
  }
  const double Leff = pL->GetVal();
  TH2 * respSum = (TH2 *)respPP->Clone("respPPsum");
  respSum->Add(respPPdi);
  TH1 * truthSum = (TH1 *)truthPP->Clone("truthPPsum");
  truthSum->Add(truthPPdi);
  TH1 * vtxSum = (TH1 *)vtxPP->Clone("vtxPPsum");
  vtxSum->Add(vtxPPdi);
  const double fzSim = vtxSum->GetBinContent(2) > 0 ? vtxSum->GetBinContent(3) / vtxSum->GetBinContent(2) : 0;
  TH1D * effPP = efficiency(respSum, truthSum, fzSim, "eff_pp");
  effPP->SetTitle("p+p (PYTHIA SI+DI, cross-section weighted)");

  // p+p MBD efficiency per analysis bin from the bit 27 / bit 31 leading-cluster spectra (sums over the bin's range)
  TH1D * epsMBD = nullptr;
  if (ppMbdSel >= 0) {
    TFile * fM = open("trig27_31_pp.root");
    TH1 * h27 = fM ? get(fM, Form("h27_s%d", ppMbdSel)) : nullptr, * h31 = fM ? get(fM, Form("h31_s%d", ppMbdSel)) : nullptr;
    if (!h27 || !h31) { printf("compute_raa: run macros/trig27_31_spectra.C first (or ppMbdSel = -1)\n"); return; }
    epsMBD = (TH1D *)effPP->Clone("eps_mbd_pp");
    epsMBD->Reset();
    epsMBD->SetTitle(TString("p+p MBD eff. = live bit 27 / live bit 31, ") + h27->GetTitle() + ";cluster #it{p}_{T} [GeV];#varepsilon_{MBD}");
    for (int b = 1; b <= epsMBD->GetNbinsX(); b++) {
      const double lo = epsMBD->GetXaxis()->GetBinLowEdge(b), hi = epsMBD->GetXaxis()->GetBinUpEdge(b);
      const int i0 = h31->FindBin(lo + 1e-3), i1 = h31->FindBin(hi - 1e-3);
      if (i0 < 1 || i1 > h31->GetNbinsX() || fabs(h31->GetXaxis()->GetBinLowEdge(i0) - lo) > 1e-6 || fabs(h31->GetXaxis()->GetBinUpEdge(i1) - hi) > 1e-6) continue;
      const double d = h31->Integral(i0, i1), n = h27->Integral(i0, i1);
      if (!(d > 0) || !(n > 0)) continue;
      const double e = n / d;
      epsMBD->SetBinContent(b, e), epsMBD->SetBinError(b, sqrt(e * (1 - e) / d));
    }
  }
  // p+p photon-event vertex efficiency (PYTHIA) on the analysis bins
  TH1D * epsVtx = nullptr;
  if (ppVtx == 1) {  // nominal: PPG12 definition, truth vertex reweighted to data per period (vtx_eff_pp.C)
    TFile * fV = open("vtxeff_pp.root");
    TH1 * hV = fV ? (TH1 *)fV->Get("eps_vtx") : nullptr;
    if (!hV) { printf("compute_raa: no eps_vtx in vtxeff_pp.root (run macros/vtx_eff_pp.C, or ppVtx = 2 / 0)\n"); return; }
    epsVtx = (TH1D *)effPP->Clone("eps_vtx_pp");
    epsVtx->Reset();
    epsVtx->SetTitle("MBD vertex |z| < 60 cm, reweighted PYTHIA;cluster #it{p}_{T} [GeV];#varepsilon_{vtx}");
    for (int b = 1; b <= epsVtx->GetNbinsX(); b++) {
      const int bv = hV->FindBin(epsVtx->GetBinCenter(b));
      epsVtx->SetBinContent(b, hV->GetBinContent(bv)), epsVtx->SetBinError(b, hV->GetBinError(bv));
    }
  } else if (ppVtx == 2) {  // old: unweighted PYTHIA P(any vertex) (mbd_eff_pp.C); counts vertices beyond 60 cm that data never has
    TFile * fV = open("mbdeff_pp.root");
    TGraphAsymmErrors * gV = fV ? (TGraphAsymmErrors *)fV->Get("sim_vtx") : nullptr;
    if (!gV || gV->GetN() == 0) { printf("compute_raa: no sim_vtx in mbdeff_pp.root (run macros/mbd_eff_pp.C, or ppVtx = 0)\n"); return; }
    epsVtx = (TH1D *)effPP->Clone("eps_vtx_pp");
    epsVtx->Reset();
    epsVtx->SetTitle("P(vertex | photon event), PYTHIA;cluster #it{p}_{T} [GeV];#varepsilon_{vtx}");
    for (int b = 1; b <= epsVtx->GetNbinsX(); b++) {
      const double x = epsVtx->GetBinCenter(b);
      int best = 0;
      for (int i = 0; i < gV->GetN(); i++) if (fabs(gV->GetPointX(i) - x) < fabs(gV->GetPointX(best) - x)) best = i;
      epsVtx->SetBinContent(b, gV->GetPointY(best)), epsVtx->SetBinError(b, std::max(gV->GetErrorYlow(best), gV->GetErrorYhigh(best)));
    }
  }
  // p+p non-collision background fraction of region A, as a divisor 1 / (1 - f)
  TH1D * bkgDiv = nullptr, * fBkg = nullptr;
  if (ppBkg) {
    TFile * fB = open("ppbkg_pp.root");
    TH1 * hfb = fB ? get(fB, "hf_bkgA") : nullptr;
    if (!hfb) { printf("compute_raa: run macros/pp_bkg_npbfit.C first (or ppBkg = 0)\n"); return; }
    fBkg = (TH1D *)effPP->Clone("f_bkg_pp");
    fBkg->Reset();
    fBkg->SetTitle("non-collision fraction of p+p region A (NPB template fit);cluster #it{p}_{T} [GeV];f_{bkg}");
    bkgDiv = (TH1D *)fBkg->Clone("bkgdiv_pp");
    for (int b = 1; b <= fBkg->GetNbinsX(); b++) {
      const int j = hfb->FindBin(fBkg->GetBinCenter(b));
      const double f = std::min(hfb->GetBinContent(j), 0.95), e = hfb->GetBinError(j);
      fBkg->SetBinContent(b, f), fBkg->SetBinError(b, e);
      bkgDiv->SetBinContent(b, 1. / (1. - f)), bkgDiv->SetBinError(b, e / pow(1. - f, 2));
    }
  }

  const TString outfile = hd + "/raa.root";
  TFile fo(outfile, "RECREATE");

  // corrected spectrum from a purity "signal" graph: value / (norm * trig * eff) per analysis bin; stat. errors keep
  // the relative bootstrap band, sys = eff and trig errors in quadrature
  struct Spec { std::vector<double> x, ex, y, eyl, eyh, sys; };
  // extras: further divisors (nullptr entries are skipped), their relative errors go to sys
  auto correct = [&](TGraphAsymmErrors * s, double norm, TH1 * trig, TH1 * eff, std::vector<TH1 *> extras = {}) {
    Spec r;
    for (int i = 0; i < s->GetN(); i++) {
      const double x = s->GetPointX(i), y = s->GetPointY(i);
      if (!(x > 0) || !(y > 0)) continue;
      const int bt = trig->FindBin(x), be = eff->FindBin(x);
      const double t = trig->GetBinContent(bt), e = eff->GetBinContent(be);
      double xe = 1, xrel2 = 0;
      for (TH1 * h : extras) {
        if (!h) continue;
        const int bx = h->FindBin(x);
        const double v = h->GetBinContent(bx);
        xe *= v, xrel2 += v > 0 ? pow(h->GetBinError(bx) / v, 2) : 0;
      }
      if (!(t > 0) || !(e > 0) || !(norm > 0) || !(xe > 0)) continue;
      const double c = y / (norm * t * e * xe);
      r.x.push_back(x), r.ex.push_back(s->GetErrorXhigh(i));
      r.y.push_back(c);
      r.eyl.push_back(c * s->GetErrorYlow(i) / y), r.eyh.push_back(c * s->GetErrorYhigh(i) / y);
      r.sys.push_back(c * sqrt(pow(trig->GetBinError(bt) / t, 2) + pow(eff->GetBinError(be) / e, 2) + xrel2));
    }
    return r;
  };
  auto graph = [](const Spec & s, const char * name, const char * title, bool sys) {
    TGraphAsymmErrors * g = new TGraphAsymmErrors(s.x.size());
    g->SetName(name), g->SetTitle(title);
    for (size_t i = 0; i < s.x.size(); i++) {
      g->SetPoint(i, s.x[i], s.y[i]);
      if (sys) g->SetPointError(i, s.ex[i], s.ex[i], s.sys[i], s.sys[i]);
      else g->SetPointError(i, 0, 0, s.eyl[i], s.eyh[i]);
    }
    return g;
  };

  // smooth-purity fit systematic (puritymaker.C / purity_smooth.h; absent for the per-bin purity): content 1, rel. error -> sys
  TH1 * purSysPP = (TH1 *)fPurPP->Get("hpurity_fit_relsys");
  printf("compute_raa: p+p purity: %s\n", purSysPP ? "smooth Pade fit (fit uncertainty in sys)" : "per-bin bootstrap");
  const Spec pp = correct(sPP, Leff, trigPP, effPP, {epsMBD, epsVtx, bkgDiv, purSysPP});
  fo.cd();
  graph(pp, "xsec_pp", "p+p;cluster #it{p}_{T} [GeV];d#sigma/d#it{p}_{T} (|#eta| < 0.7) [mb GeV^{-1}]", false)->Write();
  graph(pp, "xsec_pp_sys", "p+p, partial sys.;cluster #it{p}_{T} [GeV];d#sigma/d#it{p}_{T} [mb GeV^{-1}]", true)->Write();
  effPP->Write();
  if (epsMBD) epsMBD->Write();
  if (epsVtx) epsVtx->Write();
  if (fBkg) fBkg->Write();
  TParameter<int>("pp_mbd_sel", ppMbdSel).Write();
  TParameter<int>("norm_conv", normConv).Write();
  TParameter<int>("pp_bkg", ppBkg).Write();
  TParameter<int>("pp_vtx", ppVtx).Write();
  trigPP->Clone("trig_pp")->Write();
  TParameter<double>("L_eff_invmb", Leff).Write();
  TParameter<double>("f_z_sim_pp", fzSim).Write();
  const double vtxSim = vtxSum->GetBinContent(1) > 0 ? vtxSum->GetBinContent(2) / vtxSum->GetBinContent(1) : 0;
  TParameter<double>("eps_vtx_sim_pp", vtxSim).Write();
  printf("compute_raa: p+p  L_eff = %.4g mb^-1 (%.2f pb^-1), sim f_z = %.4f, weighted-sim vertex fraction %.4f\n", Leff, Leff * 1e-9, fzSim, vtxSim);
  if (epsMBD) printf("  eps_MBD,pp applied: live bit 27 / bit 31, selection s%d (%s)\n", ppMbdSel, epsMBD->GetTitle());
  if (epsVtx) printf("  eps_vtx,pp applied (%s)\n", ppVtx == 1 ? "vtx_eff_pp.C: |z_reco| < 60, truth-vertex reweighted, PPG12 definition" : "mbd_eff_pp.C: unweighted P(any vertex)");
  else if (vtxSim > 0.999) printf("  WARNING: every weighted p+p sim event has a vertex (w_event is 0 without one), so eps_pp does NOT include the\n"
                                  "  vertex-finding efficiency of photon events; the p+p cross section is low by that factor (not corrected)\n");
  if (fBkg) printf("  f_bkg applied (non-collision fraction of region A, NPB template fit)\n");
  auto val = [](TH1 * h, double x) { return h ? h->GetBinContent(h->FindBin(x)) : 1.; };
  auto fbv = [&](double x) { return fBkg ? fBkg->GetBinContent(fBkg->FindBin(x)) : 0.; };
  // raw signal S per bin (purity graph) for the breakdown
  auto sval = [](TGraphAsymmErrors * s, double x) { for (int i = 0; i < s->GetN(); i++) if (fabs(s->GetPointX(i) - x) < 1e-6) return s->GetPointY(i); return 0.; };
  printf("  pT   S_pp[/GeV]  L_eff[pb^-1]  trig   eps_pp  eps_vtx  eps_MBD  f_bkg  dsigma/dpT [pb/GeV]\n");
  for (size_t i = 0; i < pp.x.size(); i++)
    printf("  %4.0f  %9.4g   %6.2f      %.3f  %.3f   %.3f    %.3f    %.3f  %.4g -%.2g/+%.2g\n", pp.x[i], sval(sPP, pp.x[i]), Leff * 1e-9,
           val(trigPP, pp.x[i]), val(effPP, pp.x[i]), val(epsVtx, pp.x[i]), val(epsMBD, pp.x[i]), fbv(pp.x[i]),
           pp.y[i] * 1e9, pp.eyl[i] * 1e9, pp.eyh[i] * 1e9);

  // ---- Au+Au per class ----
  TH1 * hNevt = get(fNormAA, "hNevt");
  if (!hNevt) return;
  auto * pTrig = (TParameter<double> *)fNormAA->Get("eps_trig");
  const double epsTrigMB = pTrig ? pTrig->GetVal() : 0.70, cover = mbdcut::coverage();
  const double normScale = normConv ? epsTrigMB * 100. / cover : 1.;
  printf("compute_raa: Au+Au normalization convention %d: hNevt (eps_trig = %.3f) x %.4f%s\n", normConv, epsTrigMB, normScale,
         normConv ? Form("  (= eps_trig * 100 / coverage, coverage = %.2f%%: N_evt = N_MB * F10 * width / coverage)", cover) : "");
  fo.cd();
  TParameter<double>("norm_scale", normScale).Write();
  TParameter<double>("coverage_pct", cover).Write();
  // per-(class, bin) factor table
  TTree * tf = new TTree("factors", "every factor of R_AA = [S_AA/(N_evt*evsel*trigAA*epsAA)] / (T_AA * S_pp*(1-fbkg)/(L*trigPP*epsPP*epsVtx*epsMBD))");
  int fk;
  double fpt, fSAA, fNevt, fEvsel, vTrigAA, fEpsAA, fYield, fTAA, fSPP, fL, vTrigPP, fEpsPP, fEpsVtx, fEpsMBD, fFbkg, fXsec, fRAA;
  tf->Branch("cls", &fk), tf->Branch("pt", &fpt), tf->Branch("S_AA", &fSAA), tf->Branch("N_evt", &fNevt), tf->Branch("eps_evsel", &fEvsel);
  tf->Branch("trig_AA", &vTrigAA), tf->Branch("eps_AA", &fEpsAA), tf->Branch("yield_AA", &fYield), tf->Branch("T_AA", &fTAA);
  tf->Branch("S_pp", &fSPP), tf->Branch("L_eff", &fL), tf->Branch("trig_pp", &vTrigPP), tf->Branch("eps_pp", &fEpsPP);
  tf->Branch("eps_vtx_pp", &fEpsVtx), tf->Branch("eps_MBD_pp", &fEpsMBD), tf->Branch("f_bkg_pp", &fFbkg), tf->Branch("xsec_pp", &fXsec), tf->Branch("R_AA", &fRAA);
  std::vector<Spec> aaAll(centrality::nclass);
  for (int k = 0; k < centrality::nclass; k++) {
    const TString sfx = centrality::suffix(k), lab = centrality::label(k);
    TGraphAsymmErrors * sAA = (TGraphAsymmErrors *)fPurAA->Get("signal" + sfx);
    TH1 * trigAA = get(fTrigAA, "eff" + sfx);
    TH2 * respAA = (TH2 *)get(fEffAA, "hresp_A" + sfx);
    TH1 * truthAA = get(fEffAA, "htruth_sig" + sfx);
    if (!sAA || !trigAA || !respAA || !truthAA) { printf("compute_raa: Au+Au %s inputs incomplete\n", lab.Data()); return; }
    const double nevt = hNevt->GetBinContent(k + 1) * normScale, evsel = mbdcut::classEff(centrality::lo[k], centrality::hi[k]);
    TH1D * effAA = efficiency(respAA, truthAA, 1., "eff_auau" + sfx);
    effAA->SetTitle("Au+Au " + lab + " (embedded PYTHIA, weighted)");
    const Spec aa = correct(sAA, nevt * evsel, trigAA, effAA);
    aaAll[k] = aa;

    // R_AA: bins present in both
    Spec r;
    for (size_t i = 0; i < aa.x.size(); i++) {
      size_t j = 0;
      while (j < pp.x.size() && fabs(pp.x[j] - aa.x[i]) > 1e-6) ++j;
      if (j == pp.x.size() || !(taa[k] > 0)) continue;
      const double v = aa.y[i] / (taa[k] * pp.y[j]);
      r.x.push_back(aa.x[i]), r.ex.push_back(aa.ex[i]), r.y.push_back(v);
      r.eyl.push_back(v * sqrt(pow(aa.eyl[i] / aa.y[i], 2) + pow(pp.eyh[j] / pp.y[j], 2)));
      r.eyh.push_back(v * sqrt(pow(aa.eyh[i] / aa.y[i], 2) + pow(pp.eyl[j] / pp.y[j], 2)));
      r.sys.push_back(v * sqrt(pow(aa.sys[i] / aa.y[i], 2) + pow(pp.sys[j] / pp.y[j], 2)));
    }
    fo.cd();
    graph(aa, "yield_auau" + sfx, "Au+Au " + lab + ";cluster #it{p}_{T} [GeV];(1/N_{evt}) dN/d#it{p}_{T} (|#eta| < 0.7) [GeV^{-1}]", false)->Write();
    graph(aa, "yield_auau_sys" + sfx, "Au+Au " + lab + ", partial sys.;cluster #it{p}_{T} [GeV];(1/N_{evt}) dN/d#it{p}_{T} [GeV^{-1}]", true)->Write();
    graph(r, "raa" + sfx, "R_{AA} " + lab + ";#it{p}_{T} [GeV];#it{R}_{AA}", false)->Write();
    graph(r, "raa_sys" + sfx, "R_{AA} " + lab + ", partial sys.;#it{p}_{T} [GeV];#it{R}_{AA}", true)->Write();
    effAA->Write();
    trigAA->Clone("trig_auau" + sfx)->Write();
    TParameter<double>("taa" + sfx, taa[k]).Write();
    TParameter<double>("taa_err" + sfx, taaErr[k]).Write();
    TParameter<double>("nevt" + sfx, nevt).Write();
    TParameter<double>("evsel" + sfx, evsel).Write();
    printf("compute_raa: Au+Au %-7s N_evt = %.4g, eps_evsel = %.3f, T_AA = %.3f +- %.3f mb^-1\n", lab.Data(), nevt, evsel, taa[k], taaErr[k]);
    printf("  pT   S_AA[/GeV]  eps_AA  trig   yield[/GeV]  R_AA (stat, partial sys)\n");
    for (size_t i = 0; i < r.x.size(); i++) {
      const double x = r.x[i];
      size_t ia = 0, jp = 0;
      while (ia < aa.x.size() && fabs(aa.x[ia] - x) > 1e-6) ++ia;
      while (jp < pp.x.size() && fabs(pp.x[jp] - x) > 1e-6) ++jp;
      printf("  %4.0f  %9.4g   %.3f  %.3f  %.4g   %.3f -%.3f/+%.3f  (sys %.3f)\n", x, sval(sAA, x), val(effAA, x), val(trigAA, x),
             aa.y[ia], r.y[i], r.eyl[i], r.eyh[i], r.sys[i]);
      fk = k, fpt = x, fSAA = sval(sAA, x), fNevt = nevt, fEvsel = evsel, vTrigAA = val(trigAA, x), fEpsAA = val(effAA, x), fYield = aa.y[ia];
      fTAA = taa[k], fSPP = sval(sPP, x), fL = Leff, vTrigPP = val(trigPP, x), fEpsPP = val(effPP, x), fEpsVtx = val(epsVtx, x);
      fEpsMBD = val(epsMBD, x), fFbkg = fbv(x), fXsec = pp.y[jp], fRAA = r.y[i];
      tf->Fill();
    }
  }
  fo.cd();
  tf->Write();
  // ---- R_CP: (yield_c / T_AA,c) / (yield_40-80 / T_AA,40-80) for 0-10, 10-20, 20-40% (centrality.h classes 0-2 vs 3) ----
  // Independent of p+p and of the N_evt normalization constant (eps_trig). Stat.: both classes' bootstrap bands in
  // quadrature; partial sys.: both classes' (sim. stat., trigger) in quadrature (conservative, they partly cancel);
  // global: T_AA ratio, the two T_AA errors in quadrature (TParameter rcp_taa_err_c<k>, relative).
  const int kp = 3;
  for (int k = 0; k < kp; k++) {
    if (!(taa[k] > 0) || !(taa[kp] > 0)) continue;
    const Spec & a = aaAll[k], & p = aaAll[kp];
    Spec r;
    for (size_t i = 0; i < a.x.size(); i++) {
      size_t j = 0;
      while (j < p.x.size() && fabs(p.x[j] - a.x[i]) > 1e-6) ++j;
      if (j == p.x.size()) continue;
      const double v = (a.y[i] / taa[k]) / (p.y[j] / taa[kp]);
      r.x.push_back(a.x[i]), r.ex.push_back(a.ex[i]), r.y.push_back(v);
      r.eyl.push_back(v * sqrt(pow(a.eyl[i] / a.y[i], 2) + pow(p.eyh[j] / p.y[j], 2)));
      r.eyh.push_back(v * sqrt(pow(a.eyh[i] / a.y[i], 2) + pow(p.eyl[j] / p.y[j], 2)));
      r.sys.push_back(v * sqrt(pow(a.sys[i] / a.y[i], 2) + pow(p.sys[j] / p.y[j], 2)));
    }
    const TString sfx = centrality::suffix(k), lab = centrality::label(k) + " / " + centrality::label(kp);
    fo.cd();
    graph(r, "rcp" + sfx, "R_{CP} " + lab + ";#it{p}_{T} [GeV];#it{R}_{CP}", false)->Write();
    graph(r, "rcp_sys" + sfx, "R_{CP} " + lab + ", partial sys.;#it{p}_{T} [GeV];#it{R}_{CP}", true)->Write();
    const double gErr = sqrt(pow(taaErr[k] / taa[k], 2) + pow(taaErr[kp] / taa[kp], 2));
    TParameter<double>("rcp_taa_err" + sfx, gErr).Write();
    printf("compute_raa: R_CP %s (T_AA ratio %.3f, global rel. err %.3f)\n", lab.Data(), taa[k] / taa[kp], gErr);
    for (size_t i = 0; i < r.x.size(); i++) printf("  %4.0f   %.3f -%.3f/+%.3f  (sys %.3f)\n", r.x[i], r.y[i], r.eyl[i], r.eyh[i], r.sys[i]);
  }
  fo.cd();
  TNamed("taa_source", taaSource.Data()).Write();
  TNamed("not_included", "systematics of purity/ID/isolation, energy scale and resolution, unfolding (bin-by-bin only), eps_trig, luminosity, pileup").Write();
  fo.Close();
  printf("compute_raa: wrote %s\n", outfile.Data());
}
