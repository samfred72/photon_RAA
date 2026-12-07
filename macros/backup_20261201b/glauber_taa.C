// glauber_taa.C: <T_AA>, <N_coll>, <N_part> per centrality class from an MC Glauber (calculation; compute_raa.C
// reads its output). A stand-in until the collaboration's official values for these classes exist; to use official
// values instead, put them in macros/taa_auau.txt (see compute_raa.C), which then takes precedence.
// Usage: root -b -q 'glauber_taa.C'            (default 20k events per sigma_NN value)
//        root -b -q 'glauber_taa.C(50000, 42.)'
// Output: hists/taa_auau.root: hTAA (mb^-1), hNcoll, hNpart, bins = classes of centrality.h; the bin error of hTAA
//   is the systematic from sigma_NN = 39 and 45 mb (largest deviation), the bin errors of hNcoll/hNpart likewise.
//
// Au+Au at 200 GeV with the sPHENIX Glauber parameters (sPH-BULK-2025-01): sigma_NN = 42 +- 3 mb, Woods-Saxon
// R = 6.38 fm, a = 0.535 fm, 197 nucleons, minimum inter-nucleon distance 0.4 fm, b^2 uniform in [0, 18^2] fm^2.
// Events with N_coll >= 1 make sigma_inel; the centrality percentile is the impact-parameter quantile of those
// events (geometric centrality). sPHENIX defines centrality with the MBD charge (Glauber + NBD), which shifts
// <N_coll> mostly in peripheral classes: treat the difference as an uncertainty until official values exist.
// T_AA = <N_coll> / sigma_NN.

#include "centrality.h"

namespace glauber {

void nucleus(TRandom3 & r, double R, double a, double dmin, std::vector<double> & x, std::vector<double> & y) {
  x.clear(), y.clear();
  std::vector<double> z;
  const double rmax = R + 10 * a;
  while (x.size() < 197) {
    // r^2 * Woods-Saxon by rejection
    const double rr = rmax * r.Rndm();
    if (r.Rndm() > rr * rr / (rmax * rmax) / (1 + exp((rr - R) / a))) continue;
    const double ct = 2 * r.Rndm() - 1, st = sqrt(1 - ct * ct), ph = 2 * M_PI * r.Rndm();
    const double px = rr * st * cos(ph), py = rr * st * sin(ph), pz = rr * ct;
    bool ok = true;
    for (size_t i = 0; i < x.size() && ok; i++)
      ok = pow(px - x[i], 2) + pow(py - y[i], 2) + pow(pz - z[i], 2) >= dmin * dmin;
    if (!ok) continue;
    x.push_back(px), y.push_back(py), z.push_back(pz);
  }
}

struct Event { double b; int npart, ncoll; };

// events with N_coll >= 1
std::vector<Event> generate(int nev, double sigmaNN_mb, unsigned seed) {
  TRandom3 r(seed);
  const double R = 6.38, a = 0.535, dmin = 0.4, bmax = 18;
  const double d2 = sigmaNN_mb * 0.1 / M_PI;  // (interaction distance)^2 in fm^2; 1 mb = 0.1 fm^2
  std::vector<Event> ev;
  std::vector<double> xa, ya, xb, yb;
  int tried = 0;
  while ((int)ev.size() < nev) {
    ++tried;
    const double b = bmax * sqrt(r.Rndm());
    nucleus(r, R, a, dmin, xa, ya);
    nucleus(r, R, a, dmin, xb, yb);
    std::vector<char> wa(197, 0), wb(197, 0);
    int ncoll = 0;
    // nucleus A at +b/2, B at -b/2 along x
    for (int i = 0; i < 197; i++)
      for (int j = 0; j < 197; j++) {
        const double dx = (xa[i] + b / 2) - (xb[j] - b / 2), dy = ya[i] - yb[j];
        if (dx * dx + dy * dy < d2) { ++ncoll; wa[i] = 1; wb[j] = 1; }
      }
    if (ncoll == 0) continue;
    int npart = 0;
    for (int i = 0; i < 197; i++) npart += wa[i] + wb[i];
    ev.push_back({b, npart, ncoll});
  }
  printf("glauber: sigma_NN = %.0f mb: %d events with N_coll >= 1 of %d tried, sigma_inel = %.0f mb\n", sigmaNN_mb, nev, tried,
         double(nev) / tried * M_PI * bmax * bmax * 10);
  return ev;
}

// <N_coll>, <N_part> per class (impact-parameter quantiles)
void classMeans(std::vector<Event> ev, std::vector<double> & ncoll, std::vector<double> & npart) {
  std::sort(ev.begin(), ev.end(), [](const Event & p, const Event & q) { return p.b < q.b; });
  ncoll.assign(centrality::nclass, 0), npart.assign(centrality::nclass, 0);
  for (int k = 0; k < centrality::nclass; k++) {
    const size_t i0 = size_t(ev.size() * centrality::lo[k] / 100.), i1 = size_t(ev.size() * centrality::hi[k] / 100.);
    double sc = 0, sp = 0;
    for (size_t i = i0; i < i1; i++) sc += ev[i].ncoll, sp += ev[i].npart;
    ncoll[k] = sc / (i1 - i0), npart[k] = sp / (i1 - i0);
  }
}

}  // namespace glauber

void glauber_taa(int nev = 20000, double sigmaNN = 42., double dSigma = 3.) {
  const TString histdir = TString(gSystem->DirName(gSystem->DirName(gSystem->GetFromPipe("readlink -f " + TString(__FILE__))))) + "/hists";
  std::vector<double> nc, np, ncLo, npLo, ncHi, npHi;
  glauber::classMeans(glauber::generate(nev, sigmaNN, 4357), nc, np);
  glauber::classMeans(glauber::generate(nev, sigmaNN - dSigma, 4358), ncLo, npLo);
  glauber::classMeans(glauber::generate(nev, sigmaNN + dSigma, 4359), ncHi, npHi);

  TFile fo(histdir + "/taa_auau.root", "RECREATE");
  auto book = [](const char * n, const char * t) { return new TH1D(n, t, centrality::nclass, 0, centrality::nclass); };
  TH1D * hT = book("hTAA", "MC Glauber (impact-parameter centrality);;#LT#it{T}_{AA}#GT [mb^{-1}]");
  TH1D * hC = book("hNcoll", "MC Glauber (impact-parameter centrality);;#LT#it{N}_{coll}#GT");
  TH1D * hP = book("hNpart", "MC Glauber (impact-parameter centrality);;#LT#it{N}_{part}#GT");
  printf("glauber: class    <N_part>   <N_coll>   <T_AA> [mb^-1]  (sigma_NN %.0f +- %.0f mb)\n", sigmaNN, dSigma);
  for (int k = 0; k < centrality::nclass; k++) {
    const double T = nc[k] / sigmaNN, TLo = ncLo[k] / (sigmaNN - dSigma), THi = ncHi[k] / (sigmaNN + dSigma);
    const double eT = std::max(fabs(TLo - T), fabs(THi - T)), eC = std::max(fabs(ncLo[k] - nc[k]), fabs(ncHi[k] - nc[k]));
    const double eP = std::max(fabs(npLo[k] - np[k]), fabs(npHi[k] - np[k]));
    hT->SetBinContent(k + 1, T), hT->SetBinError(k + 1, eT);
    hC->SetBinContent(k + 1, nc[k]), hC->SetBinError(k + 1, eC);
    hP->SetBinContent(k + 1, np[k]), hP->SetBinError(k + 1, eP);
    for (TH1D * h : {hT, hC, hP}) h->GetXaxis()->SetBinLabel(k + 1, centrality::label(k));
    printf("glauber: %-7s  %6.1f +- %4.1f  %7.1f +- %5.1f  %6.2f +- %4.2f\n", centrality::label(k).Data(), np[k], eP, nc[k], eC, T, eT);
  }
  hT->Write(), hC->Write(), hP->Write();
  TParameter<double>("sigma_NN_mb", sigmaNN).Write();
  TNamed("info", "MC Glauber, Au: WS R=6.38 a=0.535 fm, dmin 0.4 fm; impact-parameter centrality; errors from sigma_NN +- 3 mb; see glauber_taa.C").Write();
  fo.Close();
  printf("glauber: wrote %s/taa_auau.root\n", histdir.Data());
}
