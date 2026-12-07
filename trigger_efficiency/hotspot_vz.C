// hotspot_vz.C: calculation. Vertex (mbd_vz) distribution of clusters in the hot-spot stripe vs all other clusters,
// from the hadded Au+Au data skim (skimTree; clusters E_T >= 12 GeV, |eta| < 0.7).
// Stripe: one tower row at phi = 1.362 (EMCal tower = 2pi/256), -0.71 < eta < -0.53 (hottest towers of the eta-phi map).
// Output: output/hotspot_vz.root with vz_<region>_<selection> (one entry per cluster with E_T > 15 GeV):
//   region: stripe, other;  selection: any (all skim events), mb (scaled MB), mb_notfired (scaled MB && !live photon12),
//   pho (scaled photon12).  Bits: MB 14 "MBD N&S >= 2, vtx < 150 cm", photon12 23 (runs >= 68220 only).
// Usage: root -b -q hotspot_vz.C      then: root -b -q draw_hotspot_vz.C
void hotspot_vz() {
  const TString dir = TString(gSystem->DirName(gSystem->GetFromPipe("readlink -f " + TString(__FILE__)))) + "/output";
  ROOT::EnableImplicitMT(8);
  ROOT::RDataFrame d("skimTree", "/sphenix/tg/tg01/jets/samfred/photon_raa/keep/hadded/auau_data.root");
  const double phiC = 1.362, dPhi = TMath::Pi() / 256, etaLo = -0.71, etaHi = -0.53, etMin = 15;
  auto inStripe = [=](const ROOT::RVec<float> &eta, const ROOT::RVec<float> &phi) {
    return eta > etaLo && eta < etaHi && abs(phi - phiC) < dPhi; };
  auto df = d.Filter("RunNumber >= 68220", "photon12 bit 23 defined")
              .Define("hard", Form("cluster_pt > %g", etMin))
              .Define("instripe", inStripe, {"cluster_eta", "cluster_phi"})
              .Define("n_stripe", "Sum(hard && instripe)").Define("n_other", "Sum(hard && !instripe)")
              .Define("mb", "ScaledTriggerVector[14]").Define("pho_live", "LiveTriggerVector[23]")
              .Define("pho_scaled", "ScaledTriggerVector[23]")
              .Filter("std::isfinite(mbd_vz)", "valid vertex");
  struct S { const char *n, *cut; };
  const std::vector<S> sels = {{"any", "true"}, {"mb", "mb"}, {"mb_notfired", "mb && !pho_live"}, {"pho", "pho_scaled"}};
  std::vector<ROOT::RDF::RResultPtr<TH1D>> hs;
  for (auto &s : sels) for (const char *r : {"stripe", "other"}) {
    // weight = number of E_T > 15 GeV clusters in the region, so the histogram counts clusters
    auto f = df.Filter(s.cut).Define("w", Form("double(n_%s)", r)).Filter("w > 0");
    hs.push_back(f.Histo1D({Form("vz_%s_%s", r, s.n), Form("clusters E_{T} > %g GeV, %s, %s;#it{v}_{z} [cm];clusters", etMin, r, s.cut),
                            75, -150, 150}, "mbd_vz", "w"));
  }
  // cluster eta vs event vz for E_T > 15 GeV clusters in the stripe phi row (all eta), all skim events: a single hot
  // tower at a fixed detector z appears at eta = asinh((z_tower - vz) / R), i.e. its eta moves with the vertex.
  auto rowEta = df.Define("row_eta", Form("cluster_eta[hard && abs(cluster_phi - %g) < %g]", phiC, dPhi))
                  .Define("row_vz", "ROOT::RVec<float>(row_eta.size(), mbd_vz)");
  auto h2 = rowEta.Histo2D({"etavz_row", Form("clusters E_{T} > %g GeV, #phi = %g row;#it{v}_{z} [cm];cluster #eta", etMin, phiC),
                            75, -150, 150, 70, -0.7, 0.7}, "row_vz", "row_eta");
  TFile out(dir + "/hotspot_vz.root", "RECREATE");
  h2->Write();
  for (auto &h : hs) {
    h->Write();
    const double tot = h->Integral(0, h->GetNbinsX() + 1);
    printf("%-26s %8.0f clusters  mean %+6.1f  rms %5.1f  frac |vz|<10: %.3f  |vz|<60: %.3f\n", h->GetName(), tot, h->GetMean(), h->GetRMS(),
           h->Integral(h->FindBin(-9.99), h->FindBin(9.99)) / tot, h->Integral(h->FindBin(-59.99), h->FindBin(59.99)) / tot);
  }
  TNamed("stripe", Form("%g < #eta < %g, #phi = %g #pm %.3f, E_{T} > %g GeV", etaLo, etaHi, phiC, dPhi, etMin)).Write();
  out.Close();
  printf("hotspot_vz: wrote %s/hotspot_vz.root\n", dir.Data());
}
