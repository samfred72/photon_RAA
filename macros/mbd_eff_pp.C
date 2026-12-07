// mbd_eff_pp.C: p+p MBD trigger and MBD vertex efficiency for photon events vs. the leading cluster pT, in the R_AA
// bins (calculation only; drawing/draw_mbd_eff.C draws it). Writes hists/mbdeff_pp.root.
// Usage: root -b -q mbd_eff_pp.C
//
// Data (keep/hadded/pp_data.root): events with the scaled bit 30 "Photon 4 GeV", which has NO MBD requirement, so the
// MBD response of photon-triggered events is unbiased. (The skim keeps every event with a cluster > 10 GeV, with or
// without a vertex.) Per event, the leading cluster with |eta| < 0.7 (eta at z = 0 when there is no vertex) gives pT.
//   denominator  bit 30 scaled, leading cluster pT in the bin, its NPB score > cut
//   numerators   MBD trigger: live bit 10 "MBD N&S >= 1";  vertex: vtx_valid (finite mbd_vz);  both
// Non-collision clusters (beam halo, cosmics) also fire bit 30 and mostly have no MBD hits, so they lower the ratio.
// The NPB score separates them: the ratio is computed for a series of NPB cuts and should rise to a plateau once the
// background is gone (collision clusters have the same NPB distribution with or without MBD response). hnpb_* hold
// the leading-cluster NPB distributions with and without a vertex, per pT bin, to check that.
// Simulation (keep/hadded/pp_photon_sim/run28_photonjet{10,20}.root, unweighted, inside each sample's
// leading-truth-photon window as histmaker.C): vertex fraction vs. the leading TRUTH signal photon pT (|eta| < 0.7,
// truth iso < 4 GeV). The simulation stores no clusters in events without a vertex, so a cluster-pT version is
// impossible there; it has no trigger vectors either. PPG12's w_event is 0 without a vertex, so unweighted counts
// are used; "sim_vtx" takes photonjet10 for bins below 22 GeV and photonjet20 above.
// Output: hden, hnum_mbd, hnum_vtx, hnum_both (TH2D: pT bin x NPB-cut index), graphs eff_mbd_npb<i>, eff_vtx_npb<i>,
// eff_vtxgivenmbd_npb<i> (Clopper-Pearson 68%), hnpb_vtx/hnpb_novtx (TH2D pT x NPB), sim_vtx_photonjet{10,20},
// sim_vtx, TNamed npb_cuts.

namespace mbdeff {
const int ncut = 8;
const double npbCut[ncut] = {-2, 0.5, 0.7, 0.8, 0.9, 0.95, 0.98, 0.99};  // -2: no NPB cut

TGraphAsymmErrors * effGraph(TH2 * num, TH2 * den, int ic, const char * name) {
  TGraphAsymmErrors * g = new TGraphAsymmErrors();
  g->SetName(name);
  const double cl = 0.682689;
  for (int b = 1; b <= den->GetNbinsX(); b++) {
    const double d = den->GetBinContent(b, ic + 1), n = num->GetBinContent(b, ic + 1);
    if (d <= 0) continue;
    const double e = n / d, lo = TEfficiency::ClopperPearson(d, n, cl, false), hi = TEfficiency::ClopperPearson(d, n, cl, true);
    const int i = g->GetN();
    const double x = den->GetXaxis()->GetBinCenter(b), w = den->GetXaxis()->GetBinWidth(b) / 2;
    g->SetPoint(i, x, e), g->SetPointError(i, w, w, e - lo, hi - e);
  }
  return g;
}
}  // namespace mbdeff

void mbd_eff_pp() {
  using namespace mbdeff;
  const double ed[] = {14, 16, 18, 20, 22, 24, 26, 28, 32};  // R_AA bins
  const int nbin = 8;
  const TString macrodir = gSystem->DirName(gSystem->GetFromPipe("readlink -f " + TString(__FILE__)));
  const TString histdir = TString(gSystem->DirName(macrodir)) + "/hists";
  const TString H = "/sphenix/tg/tg01/jets/samfred/photon_raa/keep/hadded";
  const int phoBit = 30, mbdBit = 10;

  TFile fo(histdir + "/mbdeff_pp.root", "RECREATE");
  auto h2 = [&](const char * n, const char * t) { TH2D * h = new TH2D(n, t, nbin, ed, ncut, 0, ncut); return h; };
  TH2D * hden = h2("hden", "bit 30 events;leading cluster p_{T} [GeV];NPB cut index");
  TH2D * hmbd = h2("hnum_mbd", "bit 30 events with live MBD N&S #geq 1;leading cluster p_{T} [GeV];NPB cut index");
  TH2D * hvtx = h2("hnum_vtx", "bit 30 events with an MBD vertex;leading cluster p_{T} [GeV];NPB cut index");
  TH2D * hboth = h2("hnum_both", "bit 30 events with live MBD N&S #geq 1 and a vertex;leading cluster p_{T} [GeV];NPB cut index");
  TH2D * hnpbV = new TH2D("hnpb_vtx", "bit 30, vertex;leading cluster p_{T} [GeV];NPB score", nbin, ed, 100, 0, 1);
  TH2D * hnpbN = new TH2D("hnpb_novtx", "bit 30, no vertex;leading cluster p_{T} [GeV];NPB score", nbin, ed, 100, 0, 1);

  // ---- data ----
  {
    TFile f(H + "/pp_data.root");
    TTree * t = (TTree *)f.Get("skimTree");
    if (!t) { printf("mbd_eff_pp: no skimTree in pp_data.root\n"); return; }
    bool scaled[64] = {0}, live[64] = {0};
    float vz = 0;
    std::vector<float> * pt = nullptr, * eta = nullptr, * npb = nullptr;
    t->SetBranchStatus("*", 0);
    for (auto b : {"ScaledTriggerVector", "LiveTriggerVector", "mbd_vz", "cluster_pt", "cluster_eta", "cluster_npb"}) t->SetBranchStatus(b, 1);
    t->SetBranchAddress("ScaledTriggerVector", scaled), t->SetBranchAddress("LiveTriggerVector", live);
    t->SetBranchAddress("mbd_vz", &vz);
    t->SetBranchAddress("cluster_pt", &pt), t->SetBranchAddress("cluster_eta", &eta), t->SetBranchAddress("cluster_npb", &npb);
    const Long64_t n = t->GetEntries();
    Long64_t nPho = 0;
    for (Long64_t i = 0; i < n; i++) {
      t->GetEntry(i);
      if (!scaled[phoBit]) continue;
      ++nPho;
      int il = -1;
      for (size_t k = 0; k < pt->size(); k++)
        if (fabs(eta->at(k)) < 0.7 && (il < 0 || pt->at(k) > pt->at(il))) il = k;
      if (il < 0) continue;
      const double p = pt->at(il), s = npb->at(il);
      if (p < ed[0] || p >= ed[nbin]) continue;
      const bool hasV = std::isfinite(vz), hasM = live[mbdBit];
      (hasV ? hnpbV : hnpbN)->Fill(p, std::isfinite(s) ? std::min(std::max(s, 0.), 0.9999) : -1);
      for (int c = 0; c < ncut; c++) {
        if (c > 0 && !(s > npbCut[c])) continue;
        hden->Fill(p, c + 0.5);
        if (hasM) hmbd->Fill(p, c + 0.5);
        if (hasV) hvtx->Fill(p, c + 0.5);
        if (hasM && hasV) hboth->Fill(p, c + 0.5);
      }
    }
    printf("mbd_eff_pp: data: %lld events, %lld with bit 30 scaled\n", n, nPho);
  }
  fo.cd();
  TString cuts;
  for (int c = 0; c < ncut; c++) {
    cuts += Form("%d:%s ", c, c == 0 ? "none" : Form("npb>%g", npbCut[c]));
    effGraph(hmbd, hden, c, Form("eff_mbd_npb%d", c))->Write();
    effGraph(hvtx, hden, c, Form("eff_vtx_npb%d", c))->Write();
    effGraph(hboth, hmbd, c, Form("eff_vtxgivenmbd_npb%d", c))->Write();
  }
  hden->Write(), hmbd->Write(), hvtx->Write(), hboth->Write(), hnpbV->Write(), hnpbN->Write();
  TNamed("npb_cuts", cuts.Data()).Write();

  // ---- simulation: vertex fraction vs the leading truth signal photon pT ----
  TH2D * hsd = new TH2D("hsim_den", "sim;leading truth signal photon p_{T} [GeV];sample", nbin, ed, 2, 0, 2);
  TH2D * hsn = new TH2D("hsim_vtx", "sim, vertex;leading truth signal photon p_{T} [GeV];sample", nbin, ed, 2, 0, 2);
  const char * samp[2] = {"run28_photonjet10", "run28_photonjet20"};
  const double lo[2] = {14, 22}, hi[2] = {22, 1e30};
  for (int s = 0; s < 2; s++) {
    TFile f(H + "/pp_photon_sim/" + samp[s] + ".root");
    TTree * t = (TTree *)f.Get("skimTree");
    if (!t) { printf("mbd_eff_pp: no skimTree in %s\n", samp[s]); continue; }
    float vz = 0;
    std::vector<float> * tpt = nullptr, * teta = nullptr, * tiso = nullptr;
    t->SetBranchStatus("*", 0);
    for (auto b : {"mbd_vz", "truth_photon_pt", "truth_photon_eta", "truth_photon_iso"}) t->SetBranchStatus(b, 1);
    t->SetBranchAddress("mbd_vz", &vz);
    t->SetBranchAddress("truth_photon_pt", &tpt), t->SetBranchAddress("truth_photon_eta", &teta), t->SetBranchAddress("truth_photon_iso", &tiso);
    Long64_t nIn = 0, nAll = 0, nV = 0;
    for (Long64_t i = 0; i < t->GetEntries(); i++) {
      t->GetEntry(i);
      double lead = 0;
      for (size_t k = 0; k < tpt->size(); k++) if (fabs(teta->at(k)) < 1.5) lead = std::max(lead, (double)tpt->at(k));
      if (!(lead >= lo[s] && lead < hi[s])) continue;
      ++nIn, ++nAll;
      if (std::isfinite(vz)) ++nV;
      // leading truth signal photon (|eta| < 0.7, truth isolation < 4 GeV). Clusters are unusable here: the
      // simulation stores no clusters in events without a vertex.
      double sig = 0;
      for (size_t k = 0; k < tpt->size(); k++)
        if (fabs(teta->at(k)) < 0.7 && tiso->at(k) < 4) sig = std::max(sig, (double)tpt->at(k));
      if (!(sig > 0)) continue;
      hsd->Fill(sig, s + 0.5);
      if (std::isfinite(vz)) hsn->Fill(sig, s + 0.5);
    }
    printf("mbd_eff_pp: sim %s: %lld events in the truth window, vertex fraction (all of them) %.4f\n", samp[s], nAll, nAll ? double(nV) / nAll : 0.);
  }
  fo.cd();
  hsd->Write(), hsn->Write();
  for (int s = 0; s < 2; s++) effGraph(hsn, hsd, s, Form("sim_vtx_%s", TString(samp[s]).ReplaceAll("run28_", "").Data()))->Write();
  {  // combined: photonjet10 below 22 GeV, photonjet20 from 22 GeV
    TGraphAsymmErrors * g10 = effGraph(hsn, hsd, 0, "g10"), * g20 = effGraph(hsn, hsd, 1, "g20"), * g = new TGraphAsymmErrors();
    g->SetName("sim_vtx");
    for (auto * gg : {g10, g20})
      for (int i = 0; i < gg->GetN(); i++) {
        const double x = gg->GetPointX(i);
        if ((gg == g10) != (x < 22)) continue;
        const int j = g->GetN();
        g->SetPoint(j, x, gg->GetPointY(i)), g->SetPointError(j, gg->GetErrorXlow(i), gg->GetErrorXhigh(i), gg->GetErrorYlow(i), gg->GetErrorYhigh(i));
      }
    g->Write();
  }

  // ---- printout ----
  printf("\nmbd_eff_pp: P(MBD N&S>=1 live | bit 30, leading cluster) and P(vertex | ...), per NPB cut\n");
  printf("  pT bin    ");
  for (int c = 0; c < ncut; c++) printf(" %9s", c == 0 ? "none" : Form(">%g", npbCut[c]));
  printf("\n");
  for (auto which : {0, 1}) {
    printf(which == 0 ? "  -- MBD trigger --\n" : "  -- vertex --\n");
    for (int b = 1; b <= nbin; b++) {
      printf("  %2.0f-%-2.0f    ", ed[b - 1], ed[b]);
      for (int c = 0; c < ncut; c++) {
        const double d = hden->GetBinContent(b, c + 1), nn = (which == 0 ? hmbd : hvtx)->GetBinContent(b, c + 1);
        printf(" %5.3f(%2.0fk)", d > 0 ? nn / d : 0, d / 1000);
      }
      printf("\n");
    }
  }
  printf("  -- sim vertex fraction vs leading truth signal photon pT --\n");
  for (int b = 1; b <= nbin; b++) {
    const int s = ed[b - 1] < 22 ? 0 : 1;
    const double d = hsd->GetBinContent(b, s + 1);
    printf("  %2.0f-%-2.0f     %.3f (%s, %.0f events)\n", ed[b - 1], ed[b], d > 0 ? hsn->GetBinContent(b, s + 1) / d : 0, samp[s], d);
  }
  fo.Close();
  printf("mbd_eff_pp: wrote %s/mbdeff_pp.root\n", histdir.Data());
}
