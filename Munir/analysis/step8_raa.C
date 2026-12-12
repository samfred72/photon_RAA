// step8_raa.C — Step 8: normalisation, per-event yields, R_AA and R_CP
//
//   N_evt      exposure / sigma_MB x sigma_inel x class width x vertex fraction   (sigma_MB 6.324 b, sigma_inel 6.825 b)
//   bin-by-bin h_yield_<c>          = S corr / (N_evt dE_T eps_trig)   in the reported bins 17-31 GeV
//   unfolded   h_yield_unfolded_<c> = U / (eps N_evt dpT eps_trig)
//   per T_AA   h_yield_taa(_unfolded)_<c> = yield / <T_AA>   [pb/GeV]
//   R_AA       h_raa(_unfolded)_<c> = per-T_AA yield / p+p cross section (h_xsec_0, h_xsec_unfolded_0 of the reference)
//   all        h_raa_all(_unfolded): the classes combined with weights N_evt T_AA
//   R_CP       h_rcp(_unfolded)_<c> against the scheme's last class
//   h_taa_scheme: <T_AA> +- its uncertainty per class (a normalisation uncertainty of R_AA, not in the point errors)
// Scheme "A" (0-20 / 20-50 / 50-80 %) or "B" (0-10 / 10-20 / 20-40 / 40-80 %); vertex fractions and trigger
// efficiencies (data/scheme_inputs.C) and optionally <T_AA> and its uncertainty in the scheme's class order. Default
// <T_AA>: PHENIX arXiv:1208.2254 Table I, <N_coll> averaged over the 10 % classes / 42 mb.
// Option: environment STEP8_IDSF = 7 numbers (one per class index): the efficiency multiplied by them (data-driven
// tight-ID scale factor; unset = nominal).
//
// Usage: root -l -b -q 'analysis/step8_raa.C("<step 3 merged>","<step 6>","<unfold>","<p+p reference>","vf..","eps..",
//                       "<out.root>","","B","taa0,..","dtaa0,..")'

#include <TAxis.h>
#include <TFile.h>
#include <TH1.h>
#include <TH1D.h>
#include <TSystem.h>

#include <cmath>
#include <iostream>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

#include "../common/CentClasses.h"
#include "../common/Binning.h"

namespace step8 {
std::vector<double> parse(const char* s)
{
  std::vector<double> v;
  std::string t(s);
  for (char& ch : t) if (ch == ',') ch = ' ';
  std::istringstream ss(t);
  double x;
  while (ss >> x) v.push_back(x);
  return v;
}
// top / bottom bin by bin; a bin of `top` is kept only when `bottom` has a bin with the same two edges and both are
// positive; relative errors added in quadrature
TH1D* Ratio(const std::string& name, const TH1* top, const TH1* bottom)
{
  TH1D* out = (TH1D*)top->Clone(name.c_str());
  out->Reset();
  const TAxis* tx = top->GetXaxis();
  const TAxis* bx = bottom->GetXaxis();
  auto same = [](double u, double v) { return std::fabs(u - v) < 1e-6; };
  for (int k = 1; k <= tx->GetNbins(); ++k) {
    const int m = bx->FindFixBin(tx->GetBinCenter(k));
    if (!same(bx->GetBinLowEdge(m), tx->GetBinLowEdge(k)) || !same(bx->GetBinUpEdge(m), tx->GetBinUpEdge(k))) continue;
    const double y1 = top->GetBinContent(k), y2 = bottom->GetBinContent(m);
    if (!(y1 > 0) || !(y2 > 0)) continue;
    const double q = y1 / y2;
    out->SetBinContent(k, q);
    out->SetBinError(k, q * std::sqrt(std::pow(top->GetBinError(k) / y1, 2) + std::pow(bottom->GetBinError(m) / y2, 2)));
  }
  return out;
}
}  // namespace step8

void step8_raa(const char* step3File, const char* step6File, const char* step7File, const char* ppFile, const char* vfList, const char* trigList,
                const char* outFile, const char* refFile = "", const char* scheme = "A", const char* taaList = "",
                const char* taaErrList = "")
{
  TH1::AddDirectory(false);
  const std::vector<double> pt = bins::reco(), ptTruth = bins::truth();
  const double repLo = bins::kReportLo, repHi = bins::kReportHi;
  auto reported = [&](double lo, double hi) { return lo > repLo - 1e-6 && hi < repHi + 1e-6; };
  const double sigmaMB = 6.324, sigmaInel = 6.825;
  const std::string sch = scheme ? scheme : "A";
  if (sch != "A" && sch != "B") { std::cout << "ERROR: scheme must be A or B\n"; return; }
  const std::vector<int> cls = centcls::scheme(sch);   // class indices in increasing centrality
  const int nC = (int)cls.size();
  const double* cLo = centcls::kLo;
  const double* cHi = centcls::kHi;
  std::vector<double> taaPerMb = step8::parse(taaList ? taaList : "");
  if (taaPerMb.empty()) {
    if (sch == "A") taaPerMb = {18.687, 5.763, 0.8437};   // the PPG12 config (scheme A) = PHENIX arXiv:1208.2254, <N_coll> / 42 mb
    else taaPerMb = {22.862, 14.512, 7.1607, 1.3744};       // scheme B 0-10 / 10-20 / 20-40 / 40-80 %, same source and average
  }
  std::vector<double> taaErr = step8::parse(taaErrList ? taaErrList : "");
  if (taaErr.empty() && !(taaList && taaList[0]))
    taaErr = sch == "A" ? std::vector<double>{1.856, 0.5912, 0.1397} : std::vector<double>{2.2881, 1.4238, 0.7095, 0.1935};   // same source
  if ((int)taaErr.size() != (int)cls.size()) { std::cout << "ERROR: give one <T_AA> uncertainty per class (mb^-1)\n"; return; }
  const std::vector<double> vf = step8::parse(vfList), eps = step8::parse(trigList);
  if ((int)vf.size() != nC || (int)eps.size() != nC || (int)taaPerMb.size() != nC) {
    std::cout << "ERROR: scheme " << sch << " needs " << nC << " vertex fractions, trigger efficiencies and <T_AA> values\n";
    return;
  }

  std::unique_ptr<TFile> f3(TFile::Open(step3File)), f6(TFile::Open(step6File)), f7(TFile::Open(step7File)), fpp(TFile::Open(ppFile));
  if (!f3 || f3->IsZombie() || !f6 || f6->IsZombie() || !f7 || f7->IsZombie() || !fpp || fpp->IsZombie()) { std::cout << "ERROR: cannot open an input\n"; return; }
  std::unique_ptr<TFile> fh;
  if (refFile && refFile[0]) fh.reset(TFile::Open(refFile));
  TH1* hExp = (TH1*)f3->Get("h_exposure_run");
  TH1* ppB = (TH1*)fpp->Get("h_xsec_0");
  TH1* ppU = (TH1*)fpp->Get("h_xsec_unfolded_0");
  if (!hExp || !ppB || !ppU) { std::cout << "ERROR: h_exposure_run or the p+p h_xsec_0 / h_xsec_unfolded_0 missing\n"; return; }
  const double exposure = hExp->Integral(0, -1);
  std::vector<double> idsf(centcls::kN, 1.);   // Version 5
  if (const char* e = gSystem->Getenv("STEP8_IDSF")) {
    std::vector<double> v = step8::parse(e);
    if ((int)v.size() != centcls::kN) { std::cout << "ERROR: STEP8_IDSF needs " << centcls::kN << " values\n"; return; }
    idsf = v;
    std::cout << "STEP8_IDSF (tight-ID data/sim per class index):";
    for (double y : v) std::cout << " " << y;
    std::cout << "\n";
  }
  std::cout << Form("scheme %s, exposure %.6g\n", sch.c_str(), exposure);
  for (int k = 0; k < nC; ++k)
    std::cout << Form("  %g-%g %%: vertex fraction %.4f, trigger efficiency %.4f, <T_AA> %.4g +- %.4g mb^-1 (%.1f %%)\n", cLo[cls[k]], cHi[cls[k]], vf[k],
                      eps[k], taaPerMb[k], taaErr[k], 100 * taaErr[k] / taaPerMb[k]);

  TFile out(outFile, "RECREATE");
  std::vector<TH1D*> written;
  std::vector<TH1D*> perTaa, perTaaU;
  std::vector<double> nTaa;
  for (int kc = 0; kc < nC; ++kc) {
    const int ic = cls[kc];
    const std::string c = std::to_string(ic);
    TH1* S = (TH1*)f6->Get(("h_prompt_" + c).c_str());
    TH1* corr = (TH1*)f6->Get(("h_correction_" + c).c_str());
    TH1* U = (TH1*)f7->Get(("h_unfolded_" + c).c_str());
    TH1* E = (TH1*)f7->Get(("h_eff_unfold_" + c).c_str());
    if (!S || !corr || !U || !E) { std::cout << "ERROR: missing step 6 / step 7 histograms, class " << c << "\n"; return; }
    const double width = (cHi[ic] - cLo[ic]) / 100.;
    const double norm = exposure / sigmaMB * sigmaInel * width * vf[kc];
    const double taa = taaPerMb[kc] * 1e-9;
    auto book = [&](const std::string& name, const std::vector<double>& edges) {
      TH1D* h = new TH1D((name + "_" + c).c_str(), Form("%g-%g %%;E_{T}^{#gamma} [GeV];1/N_{evt} dN/dE_{T} [GeV^{-1}]", cLo[ic], cHi[ic]), edges.size() - 1, edges.data());
      h->Sumw2();
      return h;
    };
    TH1D* yield = book("h_yield", pt);
    TH1D* yieldU = book("h_yield_unfolded", ptTruth);
    for (size_t i = 0; i + 1 < pt.size(); ++i) {
      if (!reported(pt[i], pt[i + 1])) continue;
      const int b = S->FindBin(0.5 * (pt[i] + pt[i + 1]));
      const double s = S->GetBinContent(b), sErr = S->GetBinError(b), co = corr->GetBinContent(b);
      if (s <= 0 || co <= 0) continue;
      const double coRel = corr->GetBinError(b) / co;
      const double value = s * co / (norm * (pt[i + 1] - pt[i]) * eps[kc] * idsf[ic]);
      yield->SetBinContent(i + 1, value);
      yield->SetBinError(i + 1, value * std::hypot(sErr / s, coRel));
    }
    for (int j = 1; j <= U->GetNbinsX(); ++j) {
      const double u = U->GetBinContent(j), e = E->GetBinContent(j);
      if (u <= 0 || e <= 0) continue;
      const double scale = 1 / (e * idsf[ic] * norm * (ptTruth[j] - ptTruth[j - 1]) * eps[kc]);
      yieldU->SetBinContent(j, u * scale);
      yieldU->SetBinError(j, U->GetBinError(j) * scale);
    }
    std::cout << Form("\n== %g-%g %%: N_evt %.4g, <T_AA> %.4g mb^-1, trigger efficiency %.4f\n", cLo[ic], cHi[ic], norm, taa * 1e9, eps[kc]);
    nTaa.push_back(norm * taa);
    written.push_back(yield);
    written.push_back(yieldU);
    const char* tag[2] = {"", "_unfolded"};
    TH1D* ys[2] = {yield, yieldU};
    TH1* pps[2] = {ppB, ppU};
    for (int k = 0; k < 2; ++k) {
      TH1D* t = (TH1D*)ys[k]->Clone(Form("h_yield_taa%s_%d", tag[k], ic));
      t->Scale(1 / taa);
      TH1D* raa = step8::Ratio(Form("h_raa%s_%d", tag[k], ic), t, pps[k]);
      written.push_back(t);
      written.push_back(raa);
      (k == 0 ? perTaa : perTaaU).push_back(t);
      std::cout << "  R_AA" << tag[k] << ":";
      for (int i = 1; i <= raa->GetNbinsX(); ++i)
        if (raa->GetBinContent(i) > 0) std::cout << Form("  %.0f-%.0f %.3f+-%.3f", raa->GetBinLowEdge(i), raa->GetXaxis()->GetBinUpEdge(i), raa->GetBinContent(i), raa->GetBinError(i));
      std::cout << "\n";
    }
  }
  // all classes together and R_CP
  double sumN = 0;
  for (double x : nTaa) sumN += x;
  const char* tag[2] = {"", "_unfolded"};
  TH1* pps[2] = {ppB, ppU};
  std::cout << "\n== All classes together\n";
  for (int k = 0; k < 2; ++k) {
    std::vector<TH1D*>& hs = (k == 0 ? perTaa : perTaaU);
    TH1D* all = (TH1D*)hs.front()->Clone(Form("h_yield_taa_all%s", tag[k]));
    all->Reset();
    for (size_t ic = 0; ic < hs.size(); ++ic) all->Add(hs[ic], nTaa[ic]);
    all->Scale(1 / sumN);
    TH1D* raa = step8::Ratio(Form("h_raa_all%s", tag[k]), all, pps[k]);
    written.push_back(all);
    written.push_back(raa);
    std::cout << "  R_AA" << tag[k] << ":";
    for (int i = 1; i <= raa->GetNbinsX(); ++i)
      if (raa->GetBinContent(i) > 0) std::cout << Form("  %.0f-%.0f %.3f+-%.3f", raa->GetBinLowEdge(i), raa->GetXaxis()->GetBinUpEdge(i), raa->GetBinContent(i), raa->GetBinError(i));
    std::cout << "\n";
    for (int kc = 0; kc + 1 < nC; ++kc) {   // against the scheme's last (most peripheral) class
      TH1D* rcp = step8::Ratio(Form("h_rcp%s_%d", tag[k], cls[kc]), hs[kc], hs[nC - 1]);
      written.push_back(rcp);
    }
  }
  // <T_AA> and its uncertainty per class (normalization uncertainty of R_AA), and the R_CP combination
  TH1D* hTaa = new TH1D("h_taa_scheme", Form("<T_{AA}> (PHENIX arXiv:1208.2254, <N_{coll}> / 42 mb), scheme %s;class;<T_{AA}> [mb^{-1}]", sch.c_str()), nC, 0, nC);
  std::cout << "\n<T_AA> normalization uncertainty (not in the point errors):\n";
  for (int k = 0; k < nC; ++k) {
    hTaa->SetBinContent(k + 1, taaPerMb[k]);
    hTaa->SetBinError(k + 1, taaErr[k]);
    hTaa->GetXaxis()->SetBinLabel(k + 1, Form("%g-%g", cLo[cls[k]], cHi[cls[k]]));
    const double r = taaErr[k] / taaPerMb[k], rp = taaErr[nC - 1] / taaPerMb[nC - 1];
    std::cout << Form("  %g-%g %%: R_AA %.1f %%", cLo[cls[k]], cHi[cls[k]], 100 * r);
    if (k + 1 < nC) std::cout << Form(", R_CP (against %g-%g %%, uncorrelated) %.1f %%", cLo[cls[nC - 1]], cHi[cls[nC - 1]], 100 * std::hypot(r, rp));
    std::cout << "\n";
  }
  written.push_back(hTaa);
  out.cd();
  for (TH1D* h : written) h->Write();
  out.Close();

  if (fh) {
    std::cout << "\nComparison with the reference file (largest relative difference, contents / errors):\n";
    int same = 0, diff = 0, miss = 0;
    for (TH1D* h : written) {
      TH1* hh = (TH1*)fh->Get(h->GetName());
      if (!hh) { std::cout << Form("  %-28s not in the reference file\n", h->GetName()); ++miss; continue; }
      if (hh->GetNbinsX() != h->GetNbinsX()) { std::cout << Form("  %-28s different binning *\n", h->GetName()); ++diff; continue; }
      double dv = 0, de = 0;
      for (int i = 0; i <= h->GetNbinsX() + 1; ++i) {
        const double v = hh->GetBinContent(i), e = hh->GetBinError(i);
        dv = std::max(dv, std::fabs(h->GetBinContent(i) - v) / (std::fabs(v) > 0 ? std::fabs(v) : 1.));
        de = std::max(de, std::fabs(h->GetBinError(i) - e) / (std::fabs(e) > 0 ? std::fabs(e) : 1.));
      }
      const bool bad = dv > 1e-6 || de > 1e-6;
      bad ? ++diff : ++same;
      std::cout << Form("  %-28s %.2e / %.2e %s\n", h->GetName(), dv, de, bad ? "*" : "");
    }
    std::cout << "identical " << same << ", different " << diff << ", missing " << miss << "\n";
  }
  std::cout << "Wrote " << outFile << "\n";
}
