// purity_smooth.h: smooth photon purity for puritymaker.C (smooth = 1; default for p+p only, as PPG12 Sec. 5.3).
// The bootstrap P_A points ("combined") are fitted over the analysis range with a [1/1] Pade approximant
// P = (p0 + p1 x)/(1 + p2 x); the alternative form p0 erf((x - p1)/p2) gives the functional-form systematic. The fit is
// capped at 1 and averaged over each bin, and the signal becomes S = P_fit * N_A with statistical error
// sqrt(N_A) * P_fit (PPG12 eq. 5 and text). Objects written (suffix sfx):
//   purity_fit, purity_fit_erf   TF1
//   purity_fit_band              68.3% CI of the Pade fit (covariance; scaled by sqrt(chi2/ndf) when that exceeds 1)
//   hpurity_fit                  bin-averaged P_fit (error: CI half-width)
//   hpurity_fit_relsys           content 1, error = relative purity-fit systematic (CI (+) |erf - Pade|), for compute_raa.C
//   signal                       fit-based signal per GeV (puritymaker.C writes the per-bin one as signal_binned)
#pragma once

void smoothSignal(TFile * fout, TGraphAsymmErrors * pts, TH1D * hA, const TString & sfx, const TString & species, const TString & title) {
  TGraphAsymmErrors g;  // fit input: finite points with nonzero errors
  for (int i = 0; i < pts->GetN(); i++) {
    const double y = pts->GetPointY(i), el = pts->GetErrorYlow(i), eh = pts->GetErrorYhigh(i);
    if (!std::isfinite(y) || !(el > 0) || !(eh > 0)) continue;
    const int j = g.GetN();
    g.SetPoint(j, pts->GetPointX(i), y), g.SetPointError(j, pts->GetErrorXlow(i), pts->GetErrorXhigh(i), el, eh);
  }
  const double x0 = hA->GetXaxis()->GetXmin(), x1 = hA->GetXaxis()->GetXmax();
  TF1 * fp = new TF1("purity_fit" + sfx, "([0] + [1]*x)/(1 + [2]*x)", x0, x1);
  fp->SetParameters(-0.2, 0.1, 0.08);
  TF1 * fe = new TF1("purity_fit_erf" + sfx, "[0]*TMath::Erf((x - [1])/[2])", x0, x1);
  fe->SetParameters(0.95, 5, 15);
  TFitResultPtr r = g.Fit(fp, "S Q N R");
  g.Fit(fe, "Q N R");
  const double chi2 = fp->GetChisquare(), ndf = fp->GetNDF(), scale = ndf > 0 ? std::max(1., sqrt(chi2 / ndf)) : 1.;
  printf("  smooth purity: Pade [1/1] chi2/ndf = %.1f/%.0f (CI scale %.2f); erf chi2/ndf = %.1f/%d; %d points\n", chi2, ndf,
         scale, fe->GetChisquare(), fe->GetNDF(), g.GetN());
  printf("    Pade p0 %.4f p1 %.4f p2 %.4f; erf p0 %.3f p1 %.2f p2 %.2f\n", fp->GetParameter(0), fp->GetParameter(1),
         fp->GetParameter(2), fe->GetParameter(0), fe->GetParameter(1), fe->GetParameter(2));
  const int nb = hA->GetNbinsX();
  TH1D * hP = (TH1D *)hA->Clone("hpurity_fit" + sfx);
  hP->Reset("ICES");
  TH1D * hR = (TH1D *)hA->Clone("hpurity_fit_relsys" + sfx);
  hR->Reset("ICES");
  TGraphAsymmErrors * band = new TGraphAsymmErrors(nb);
  band->SetName("purity_fit_band" + sfx);
  TGraphAsymmErrors * oS = new TGraphAsymmErrors(nb);
  oS->SetName("signal" + sfx);
  oS->SetTitle(Form("%s %s purity-corrected photon yield (smooth purity);cluster #it{p}_{T} [GeV];photons / GeV", species.Data(), title.Data()));
  for (int i = 0; i < nb; i++) {
    const double lo = hA->GetBinLowEdge(i + 1), w = hA->GetBinWidth(i + 1), x = lo + w / 2;
    const double P = std::min(1., fp->Integral(lo, lo + w) / w), Pe = std::min(1., fe->Integral(lo, lo + w) / w);
    double ci = 0;
    if (r.Get() && r->IsValid()) {
      double xx[1] = {x}, cc[1] = {0};
      r->GetConfidenceIntervals(1, 1, 1, xx, cc, 0.682689, false);
      ci = cc[0] * scale;
    }
    const double rel = P > 0 ? sqrt(ci * ci + (Pe - P) * (Pe - P)) / P : 0;
    hP->SetBinContent(i + 1, P), hP->SetBinError(i + 1, ci);
    hR->SetBinContent(i + 1, 1), hR->SetBinError(i + 1, rel);
    band->SetPoint(i, x, P), band->SetPointError(i, w / 2, w / 2, ci, std::min(ci, 1 - P));
    const double NA = hA->GetBinContent(i + 1);
    oS->SetPoint(i, x, P * NA / w), oS->SetPointError(i, w / 2, w / 2, P * sqrt(NA) / w, P * sqrt(NA) / w);
    printf("  pT %4.0f-%4.0f  P_fit = %.3f +- %.3f (erf %.3f)  N_A = %6.0f  rel. purity-fit sys %.3f\n", lo, lo + w, P, ci, Pe, NA, rel);
  }
  fout->cd();
  fp->Write(), fe->Write(), band->Write(), hP->Write(), hR->Write(), oS->Write();
}
