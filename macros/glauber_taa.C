// glauber_taa.C: <N_part>, <N_coll> and <T_AA> per centrality class (centrality.h) from the official sPHENIX Au+Au
// Glauber ntuple of the centrality module:
//   /sphenix/user/samfred/projects/centrality/glauber/glau_auau_ntuple_nominal.root, nt_Au_Au (sigma_NN = 42 mb,
//   100k inelastic events; branches Npart, Ncoll, B)
// Centrality: the events are ordered by N_part (the centrality module fits the MBD charge as an NBD convolution over
// the Glauber N_part distribution, so multiplicity follows N_part); ties are broken at random. Percentiles are over
// all ntuple events, i.e. fractions of sigma_inel, as the data classes are.
// T_AA = <N_coll> / sigma_NN. The bin error of hTAA (and hNcoll, hNpart) is the difference to impact-parameter
// ordering, in quadrature with the statistical error of the mean. The ntuple exists only at 42 mb (the 39/45 mb
// variants in that directory hold N_part histograms only), so the sigma_NN dependence is not included.
// Output: hists/taa_auau.root: hTAA (mb^-1), hNcoll, hNpart (bins = classes), TParameter sigma_NN_mb, TNamed info.
// Usage: root -b -q glauber_taa.C
#include "centrality.h"

void glauber_taa(const char * ntfile = "/sphenix/user/samfred/projects/centrality/glauber/glau_auau_ntuple_nominal.root",
                 double sigmaNN = 42.) {
  const TString macrodir = gSystem->DirName(gSystem->GetFromPipe("readlink -f " + TString(__FILE__)));
  const TString histdir = TString(gSystem->DirName(macrodir)) + "/hists";
  TFile fi(ntfile);
  TTree * nt = (TTree *)fi.Get("nt_Au_Au");
  if (!nt) { printf("glauber_taa: no nt_Au_Au in %s\n", ntfile); return; }
  float npart, ncoll, b;
  nt->SetBranchAddress("Npart", &npart), nt->SetBranchAddress("Ncoll", &ncoll), nt->SetBranchAddress("B", &b);
  struct Ev { double np, nc, b, r; };
  std::vector<Ev> ev;
  TRandom3 rnd(4357);
  for (Long64_t i = 0; i < nt->GetEntries(); i++) {
    nt->GetEntry(i);
    if (ncoll < 1) continue;
    ev.push_back({npart, ncoll, b, rnd.Rndm()});
  }
  const size_t n = ev.size();
  // class means for a given ordering (most central first)
  auto means = [&](std::vector<Ev> v, bool byNpart, double * mc, double * mp, double * ec, double * ep) {
    if (byNpart) std::sort(v.begin(), v.end(), [](const Ev & a, const Ev & c) { return a.np != c.np ? a.np > c.np : a.r < c.r; });
    else std::sort(v.begin(), v.end(), [](const Ev & a, const Ev & c) { return a.b < c.b; });
    for (int k = 0; k < centrality::nclass; k++) {
      const size_t i0 = size_t(centrality::lo[k] / 100. * n), i1 = size_t(centrality::hi[k] / 100. * n);
      double sc = 0, sc2 = 0, sp = 0, sp2 = 0;
      for (size_t i = i0; i < i1; i++) sc += v[i].nc, sc2 += v[i].nc * v[i].nc, sp += v[i].np, sp2 += v[i].np * v[i].np;
      const double m = i1 - i0;
      mc[k] = sc / m, mp[k] = sp / m;
      ec[k] = sqrt(std::max(0., sc2 / m - mc[k] * mc[k]) / m), ep[k] = sqrt(std::max(0., sp2 / m - mp[k] * mp[k]) / m);
    }
  };
  double nc[5], np[5], enc[5], enp[5], ncB[5], npB[5], d1[5], d2[5];
  means(ev, true, nc, np, enc, enp);
  means(ev, false, ncB, npB, d1, d2);
  gSystem->mkdir(histdir, true);
  TFile fo(histdir + "/taa_auau.root", "RECREATE");
  auto book = [&](const char * nm, const char * t) {
    TH1D * h = new TH1D(nm, t, centrality::nclass, 0, centrality::nclass);
    for (int k = 0; k < centrality::nclass; k++) h->GetXaxis()->SetBinLabel(k + 1, centrality::label(k));
    return h;
  };
  TH1D * hT = book("hTAA", "official Glauber (N_{part}-ordered centrality);;#LT#it{T}_{AA}#GT [mb^{-1}]");
  TH1D * hC = book("hNcoll", "official Glauber (N_{part}-ordered centrality);;#LT#it{N}_{coll}#GT");
  TH1D * hP = book("hNpart", "official Glauber (N_{part}-ordered centrality);;#LT#it{N}_{part}#GT");
  printf("glauber_taa: %zu events from %s, sigma_NN = %.0f mb\n", n, ntfile, sigmaNN);
  printf("  class    <N_part>        <N_coll>          <T_AA> [mb^-1]     (b-ordered: N_coll, T_AA)\n");
  for (int k = 0; k < centrality::nclass; k++) {
    const double eC = sqrt(pow(nc[k] - ncB[k], 2) + enc[k] * enc[k]), eP = sqrt(pow(np[k] - npB[k], 2) + enp[k] * enp[k]);
    hC->SetBinContent(k + 1, nc[k]), hC->SetBinError(k + 1, eC);
    hP->SetBinContent(k + 1, np[k]), hP->SetBinError(k + 1, eP);
    hT->SetBinContent(k + 1, nc[k] / sigmaNN), hT->SetBinError(k + 1, eC / sigmaNN);
    printf("  %-7s %6.1f +- %4.1f   %7.1f +- %5.1f   %6.3f +- %5.3f    (%7.1f, %6.3f)\n", centrality::label(k).Data(), np[k], eP,
           nc[k], eC, nc[k] / sigmaNN, eC / sigmaNN, ncB[k], ncB[k] / sigmaNN);
  }
  hT->Write(), hC->Write(), hP->Write();
  TParameter<double>("sigma_NN_mb", sigmaNN).Write();
  TNamed("info", (TString("official Glauber ntuple ") + ntfile + "; N_part-ordered centrality; errors: b-ordering difference + stat; see glauber_taa.C").Data()).Write();
  fo.Close();
  printf("glauber_taa: wrote %s/taa_auau.root\n", histdir.Data());
}
