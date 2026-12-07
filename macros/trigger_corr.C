// trigger_corr.C: photon-trigger efficiency in the analysis pT bins (calculation; compute_raa.C applies it).
// Usage: root -b -q 'trigger_corr.C("auau")'   (or "pp")
// Output: hists/trigcorr_<species>.root
//   eff[_c<k>]          TH1D in the analysis bins (histmaker.C): the efficiency applied (see "nominal" below)
//   eff_perbin[_c<k>]   TGraphAsymmErrors, Clopper-Pearson 68% per analysis bin
//   plateau[_c<k>]      TParameter: N(fired)/N(ref) summed over leading ET in [plateauLo, 32) GeV
// nominal: the per-bin value where the bin's reference count is >= minDen, else the plateau; bins below the
// first populated reference bin get 0 (no correction possible; compute_raa.C drops them).
//
// Efficiency as PPG12 Eq. 2: N(scaled[MB] && live[photon]) / N(scaled[MB]) vs the leading photon E_T.
//   Au+Au: trigger_efficiency/output/trigeff_auau.root (all 2446 runs, fat trees; leading photon candidate E_T,
//          |v_z| < 10 cm, per centrality class), photon12 = "Photon 12 GeV + MBD NS >= 2, vtx < 150 cm" vs
//          "MBD N&S >= 2, vtx < 150 cm". 0-80% is the sum of the four classes; no suffix (all centralities) = c0_100.
//   p+p:   hists/pp_data_hists.root htrigeffnum/htrigeffden (histmaker.C: leading cluster pT, bit 30 "Photon 4 GeV"
//          vs bit 10 "MBD N&S >= 1"); few reference events, so the plateau is the nominal almost everywhere.
// The MB reference events of both are DST_JETCALO-filtered (jet > 5 GeV or cluster > 7 GeV), which keeps every
// event with a >= 10 GeV cluster, so the turn-on above 10 GeV is unaffected.

#include "centrality.h"

void trigger_corr(const char * speciesArg = "auau", double minDen = 200, double plateauLoAuAu = 14, double plateauLoPP = 10) {
  const TString species = speciesArg;
  const TString top = gSystem->DirName(gSystem->DirName(gSystem->GetFromPipe("readlink -f " + TString(__FILE__))));
  const TString histdir = top + "/hists";
  const int nb = 10;
  const double edges[nb + 1] = {10, 12, 14, 16, 18, 20, 22, 24, 26, 28, 32};  // histmaker.C analysis bins

  // (suffix, numerator, denominator) sets in 1-GeV bins
  struct Set { TString sfx, label; TH1 * num; TH1 * den; };
  std::vector<Set> sets;
  double plateauLo = plateauLoPP;
  TString source;
  if (species == "auau") {
    plateauLo = plateauLoAuAu;
    source = top + "/trigger_efficiency/output/trigeff_auau.root";
    TFile * f = TFile::Open(source);
    if (!f || f->IsZombie()) { printf("trigger_corr: cannot open %s\n", source.Data()); return; }
    auto get = [&](const char * what, const char * c) {
      TH1 * h = (TH1 *)f->Get(Form("%s_photon12_lead_et_vz10_%s", what, c));
      if (!h) printf("trigger_corr: missing %s_photon12_lead_et_vz10_%s\n", what, c);
      return h;
    };
    // class tags c<lo>_<hi> of centrality.h (make_trigeff.C must provide them)
    TH1 * n80 = nullptr, * d80 = nullptr;
    for (int k = 0; k < 4; k++) {
      const TString tag = Form("c%d_%d", centrality::lo[k], centrality::hi[k]);
      TH1 * n = get("num", tag), * d = get("den", tag);
      if (!n || !d) return;
      sets.push_back({centrality::suffix(k), centrality::label(k), n, d});
      if (!n80) n80 = (TH1 *)n->Clone("n80"), d80 = (TH1 *)d->Clone("d80"), n80->SetDirectory(nullptr), d80->SetDirectory(nullptr);
      else n80->Add(n), d80->Add(d);
    }
    sets.push_back({centrality::suffix(4), centrality::label(4), n80, d80});
    TH1 * na = get("num", "c0_100"), * da = get("den", "c0_100");
    if (!na || !da) return;
    sets.push_back({"", "all centralities", na, da});
  } else if (species == "pp") {
    source = histdir + "/pp_data_hists.root";
    TFile * f = TFile::Open(source);
    TH1 * n = f ? (TH1 *)f->Get("htrigeffnum") : nullptr, * d = f ? (TH1 *)f->Get("htrigeffden") : nullptr;
    if (!n || !d) { printf("trigger_corr: no htrigeffnum/htrigeffden in %s\n", source.Data()); return; }
    sets.push_back({"", "p+p", n, d});
  } else { printf("trigger_corr: species must be auau or pp\n"); return; }

  const TString outfile = histdir + "/trigcorr_" + species + ".root";
  TFile fo(outfile, "RECREATE");
  printf("trigger_corr %s: %s\n", species.Data(), source.Data());
  for (auto & s : sets) {
    auto sum = [&](TH1 * h, double lo, double hi) { return h->Integral(h->FindBin(lo + 1e-3), h->FindBin(hi - 1e-3)); };
    const double pn = sum(s.num, plateauLo, edges[nb]), pd = sum(s.den, plateauLo, edges[nb]);
    const double plat = pd > 0 ? pn / pd : 0;
    const double cl = 0.682689;
    const double pLo = pd > 0 ? TEfficiency::ClopperPearson(pd, pn, cl, false) : 0, pHi = pd > 0 ? TEfficiency::ClopperPearson(pd, pn, cl, true) : 0;
    TH1D * he = new TH1D("eff" + s.sfx, Form("%s %s;cluster #it{p}_{T} [GeV];trigger efficiency", species.Data(), s.label.Data()), nb, edges);
    TGraphAsymmErrors * g = new TGraphAsymmErrors();
    g->SetName("eff_perbin" + s.sfx);
    g->SetTitle(he->GetTitle());
    double firstDen = -1;
    printf("  %-17s plateau (>= %g GeV) %.4f -%.4f/+%.4f (%.0f ref events):", s.label.Data(), plateauLo, plat, plat - pLo, pHi - plat, pd);
    for (int b = 0; b < nb; b++) {
      const double n = sum(s.num, edges[b], edges[b + 1]), d = sum(s.den, edges[b], edges[b + 1]);
      const double x = 0.5 * (edges[b] + edges[b + 1]), ex = 0.5 * (edges[b + 1] - edges[b]);
      if (d > 0) {
        const double e = n / d, lo = TEfficiency::ClopperPearson(d, n, cl, false), hi = TEfficiency::ClopperPearson(d, n, cl, true);
        const int i = g->GetN();
        g->SetPoint(i, x, e);
        g->SetPointError(i, ex, ex, e - lo, hi - e);
        if (firstDen < 0) firstDen = edges[b];
        if (d >= minDen) he->SetBinContent(b + 1, e), he->SetBinError(b + 1, 0.5 * (hi - lo));
        else he->SetBinContent(b + 1, plat), he->SetBinError(b + 1, 0.5 * (pHi - pLo));
      }
      // no reference events in the bin: 0 below the first populated bin, the plateau above it
      else if (firstDen >= 0) he->SetBinContent(b + 1, plat), he->SetBinError(b + 1, 0.5 * (pHi - pLo));
      printf(" %.3f", he->GetBinContent(b + 1));
    }
    printf("\n");
    fo.cd();
    he->Write();
    g->Write();
    TParameter<double>("plateau" + s.sfx, plat).Write();
  }
  TNamed("source", source.Data()).Write();
  TNamed("nominal", Form("per bin if >= %g reference events, else the plateau over leading E_T >= %g GeV; 0 below the first populated bin", minDen, plateauLo)).Write();
  fo.Close();
  printf("trigger_corr: wrote %s\n", outfile.Data());
}
