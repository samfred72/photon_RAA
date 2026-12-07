// compute_raa.C: corrected Au+Au yields, the p+p cross section and R_AA per centrality class (calculation;
// drawing/draw_raa.C only reads its output).
// Usage: root -b -q 'compute_raa.C'
// Output: hists/raa.root
//
//   Au+Au per-event yield, class c:  Y(c)   = S_AA(c) / (N_evt(c) * eps_trig,AA(c) * eps_AA(c))        [GeV^-1]
//   p+p cross section:               sigma  = S_pp    / (L_eff * eps_trig,pp * eps_pp)                [mb GeV^-1]
//   R_AA(c) = Y(c) / (T_AA(c) * sigma)
// all for |eta| < 0.7, in the cluster-pT bins of histmaker.C where the purity solve exists (14-32 GeV).
//
// Inputs (hists/):
//   purity_<sp>.root     S = P_A * N_A per GeV: "signal[_c<k>]" (bootstrap median, 16-84% band = stat. error)
//   norm_auau.root       hNevt (make_norm.C);  norm_pp.root  L_eff_invmb (|v_z| < 10 cm, all-z vertex fraction)
//   trigcorr_<sp>.root   eff[_c<k>] (trigger_corr.C)
//   efficiency (histmaker.C): bin-by-bin, eps(b) = N(truth signal photon matched to a region-A cluster in reco bin b)
//                        / N(truth signal photons with truth pT in bin b): reconstruction, photon ID (tight), isolation
//                        and pT migration together (no regularized unfolding yet; hresp_A is stored for it).
//     p+p:   pp_photon_sim_weighted + pp_photon_di_weighted (the PPG12 SI+DI mixture); the truth count is all-z, so
//            it is multiplied by the simulation's f_z = P(|v_z| < 10 | vertex) (hvtx_sim). eps_pp would then include
//            the vertex-finding efficiency of photon events, but PPG12's w_event is 0 for events without a vertex,
//            so it does not: the missing factor is printed as a warning and listed in "not_included".
//     Au+Au: auau_photon_embedded_weighted (per class).
// Also R_CP (rcp_c<k>, k = 0-2, relative to 50-80%).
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

void compute_raa() {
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

  const TString outfile = hd + "/raa.root";
  TFile fo(outfile, "RECREATE");

  // corrected spectrum from a purity "signal" graph: value / (norm * trig * eff) per analysis bin; stat. errors keep
  // the relative bootstrap band, sys = eff and trig errors in quadrature
  struct Spec { std::vector<double> x, ex, y, eyl, eyh, sys; };
  auto correct = [&](TGraphAsymmErrors * s, double norm, TH1 * trig, TH1 * eff) {
    Spec r;
    for (int i = 0; i < s->GetN(); i++) {
      const double x = s->GetPointX(i), y = s->GetPointY(i);
      if (!(x > 0) || !(y > 0)) continue;
      const int bt = trig->FindBin(x), be = eff->FindBin(x);
      const double t = trig->GetBinContent(bt), e = eff->GetBinContent(be);
      if (!(t > 0) || !(e > 0) || !(norm > 0)) continue;
      const double c = y / (norm * t * e);
      r.x.push_back(x), r.ex.push_back(s->GetErrorXhigh(i));
      r.y.push_back(c);
      r.eyl.push_back(c * s->GetErrorYlow(i) / y), r.eyh.push_back(c * s->GetErrorYhigh(i) / y);
      r.sys.push_back(c * sqrt(pow(trig->GetBinError(bt) / t, 2) + pow(eff->GetBinError(be) / e, 2)));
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

  const Spec pp = correct(sPP, Leff, trigPP, effPP);
  fo.cd();
  graph(pp, "xsec_pp", "p+p;cluster #it{p}_{T} [GeV];d#sigma/d#it{p}_{T} (|#eta| < 0.7) [mb GeV^{-1}]", false)->Write();
  graph(pp, "xsec_pp_sys", "p+p, partial sys.;cluster #it{p}_{T} [GeV];d#sigma/d#it{p}_{T} [mb GeV^{-1}]", true)->Write();
  effPP->Write();
  trigPP->Clone("trig_pp")->Write();
  TParameter<double>("L_eff_invmb", Leff).Write();
  TParameter<double>("f_z_sim_pp", fzSim).Write();
  const double vtxSim = vtxSum->GetBinContent(1) > 0 ? vtxSum->GetBinContent(2) / vtxSum->GetBinContent(1) : 0;
  TParameter<double>("eps_vtx_sim_pp", vtxSim).Write();
  printf("compute_raa: p+p  L_eff = %.4g mb^-1 (%.2f pb^-1), sim f_z = %.4f, weighted-sim vertex fraction %.4f\n", Leff, Leff * 1e-9, fzSim, vtxSim);
  if (vtxSim > 0.999) printf("  WARNING: every weighted p+p sim event has a vertex (w_event is 0 without one), so eps_pp does NOT include the\n"
                             "  vertex-finding efficiency of photon events; the p+p cross section is low by that factor (not corrected)\n");
  printf("  pT     eps_pp  trig   dsigma/dpT [pb/GeV]\n");
  for (size_t i = 0; i < pp.x.size(); i++)
    printf("  %4.0f   %.3f  %.3f  %.4g -%.2g/+%.2g\n", pp.x[i], effPP->GetBinContent(effPP->FindBin(pp.x[i])),
           trigPP->GetBinContent(trigPP->FindBin(pp.x[i])), pp.y[i] * 1e9, pp.eyl[i] * 1e9, pp.eyh[i] * 1e9);

  // ---- Au+Au per class ----
  TH1 * hNevt = get(fNormAA, "hNevt");
  if (!hNevt) return;
  std::vector<Spec> aaAll(centrality::nclass);
  for (int k = 0; k < centrality::nclass; k++) {
    const TString sfx = centrality::suffix(k), lab = centrality::label(k);
    TGraphAsymmErrors * sAA = (TGraphAsymmErrors *)fPurAA->Get("signal" + sfx);
    TH1 * trigAA = get(fTrigAA, "eff" + sfx);
    TH2 * respAA = (TH2 *)get(fEffAA, "hresp_A" + sfx);
    TH1 * truthAA = get(fEffAA, "htruth_sig" + sfx);
    if (!sAA || !trigAA || !respAA || !truthAA) { printf("compute_raa: Au+Au %s inputs incomplete\n", lab.Data()); return; }
    const double nevt = hNevt->GetBinContent(k + 1);
    TH1D * effAA = efficiency(respAA, truthAA, 1., "eff_auau" + sfx);
    effAA->SetTitle("Au+Au " + lab + " (embedded PYTHIA, weighted)");
    const Spec aa = correct(sAA, nevt, trigAA, effAA);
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
    printf("compute_raa: Au+Au %-7s N_evt = %.4g, T_AA = %.3f +- %.3f mb^-1\n", lab.Data(), nevt, taa[k], taaErr[k]);
    printf("  pT     eps_AA  trig   R_AA (stat, partial sys)\n");
    for (size_t i = 0; i < r.x.size(); i++)
      printf("  %4.0f   %.3f  %.3f  %.3f -%.3f/+%.3f  (sys %.3f)\n", r.x[i], effAA->GetBinContent(effAA->FindBin(r.x[i])),
             trigAA->GetBinContent(trigAA->FindBin(r.x[i])), r.y[i], r.eyl[i], r.eyh[i], r.sys[i]);
  }
  // ---- R_CP: (yield_c / T_AA,c) / (yield_50-80 / T_AA,50-80) for 0-10, 10-30, 30-50% ----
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
  TNamed("not_included", "p+p photon-event vertex-finding efficiency (weighted sim has no vertexless events); systematics of purity/ID/isolation, energy scale and resolution, unfolding (bin-by-bin only), eps_trig, luminosity, pileup").Write();
  fo.Close();
  printf("compute_raa: wrote %s\n", outfile.Data());
}
