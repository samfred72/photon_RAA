// add_MC_hists.C: combine the per-sample histograms of one p+p simulation lane into a cross-section-weighted sum.
// Usage: root -b -q 'add_MC_hists.C("pp_photon_sim")'
//        lanes: pp_photon_sim, pp_photon_di, pp_inclusive_sim, pp_inclusive_di
//
// Inputs: hists/<sample>_hists.root written by histmaker.C for each per-sample file of the lane
// (keep/hadded/<lane>/<sample>.root). histmaker.C fills p+p simulation with the PPG12 event weight
//   w_event = (sigma_s / sigma_ref) * vertex * sidi * period   for events inside their sample's
//   leading-truth-pT window (w_active == 1), and 0 otherwise,
// as stored in the RecoilJets trees (meta/job "ppg12_weights"). Each sample is then normalized by its number of
// events N_s (hEvents bin 1) and the sum is scaled by sigma_ref:
//   H = sigma_ref * sum_s h_s / N_s          (pb per bin)
// The double-interaction fraction is inside w_sidi, so the SI lane and its DI partner (e.g. pp_photon_sim and
// pp_photon_di) add up to the PPG12 SI+DI mixture. w_period is the 0 mrad luminosity share (0.7334): every part
// in this release is 0 mrad.
// Embedded Au+Au photon lane (auau_photon_embedded): histmaker.C fills each sample with its per-event cross section
// (pb, embeddedPhoton12 2.81394e-4, embeddedPhoton20 1.30791e-5) inside its truth window, so the samples are
// summed as they are (scale 1): H = sum_s h_s (pb per bin).
// Output: hists/<lane>_weighted_hists.root

void add_MC_hists(const char * lane) {

  // reference cross sections (pb) from meta/job "ppg12_weights" of the collaborator_v3 trees: w_slice = sigma_s / sigma_ref
  std::map<TString, double> sigmaRef = {{"pp_photon_sim", 130.4461}, {"pp_photon_di", 130.4461},
                                        {"pp_inclusive_sim", 7.3113}, {"pp_inclusive_di", 7.3113}};
  const TString l = lane;
  const bool embedded = l == "auau_photon_embedded";  // absolute per-event weights: scale 1
  if (l.BeginsWith("auau") && !embedded) {
    printf("add_MC_hists: %s has no sample weights yet; only auau_photon_embedded can be combined.\n", lane);
    return;
  }
  if (!embedded && !sigmaRef.count(l)) { printf("add_MC_hists: unknown or non-simulation lane '%s'\n", lane); return; }

  const TString histdir = TString(gSystem->DirName(gSystem->DirName(gSystem->GetFromPipe("readlink -f " + TString(__FILE__))))) + "/hists";
  const TString hadded = "/sphenix/tg/tg01/jets/samfred/photon_raa/keep/hadded/" + l;

  // the lane's samples, from the per-sample merged skims
  std::vector<TString> samples;
  void * d = gSystem->OpenDirectory(hadded);
  if (!d) { printf("add_MC_hists: cannot read %s\n", hadded.Data()); return; }
  while (const char * e = gSystem->GetDirEntry(d)) {
    TString s = e;
    if (s.EndsWith(".root")) samples.push_back(s(0, s.Length() - 5));
  }
  gSystem->FreeDirectory(d);
  std::sort(samples.begin(), samples.end());
  if (samples.empty()) { printf("add_MC_hists: no samples in %s\n", hadded.Data()); return; }

  std::map<TString, TH1 *> sum;  // by histogram name
  std::vector<TString> names;
  TString report;
  for (auto & s : samples) {
    const TString fn = histdir + "/" + s + "_hists.root";
    TFile * f = TFile::Open(fn, "READ");
    if (!f || f->IsZombie()) { printf("add_MC_hists: missing %s - run histmaker.C on %s/%s.root\n", fn.Data(), hadded.Data(), s.Data()); return; }
    auto tag = [&](const char * k) { TObject * o = f->Get(k); return TString(o ? o->GetTitle() : ""); };
    if (tag("lane") != l || tag("sample") != s) { printf("add_MC_hists: %s is tagged lane '%s' sample '%s'\n", fn.Data(), tag("lane").Data(), tag("sample").Data()); return; }
    if (tag("weighted") != "1") { printf("add_MC_hists: %s was not filled with event weights - rerun the current histmaker.C\n", fn.Data()); return; }
    TH1 * hev = (TH1 *)f->Get("hEvents");
    const double N = hev ? hev->GetBinContent(1) : 0;
    if (!(N > 0)) { printf("add_MC_hists: no event count (hEvents bin 1) in %s\n", fn.Data()); return; }
    const double scale = embedded ? 1. : sigmaRef[l] / N;
    report += Form("  %-28s N = %.0f, scale = %.6g%s\n", s.Data(), N, scale, embedded ? "" : " pb (sigma_ref/N)");

    for (auto * k : *f->GetListOfKeys()) {
      TObject * o = ((TKey *)k)->ReadObj();
      if (!o->InheritsFrom(TH1::Class()) || TString(o->GetName()) == "hEvents") continue;
      TH1 * h = (TH1 *)o;
      if (!sum.count(h->GetName())) {
        sum[h->GetName()] = (TH1 *)h->Clone();
        sum[h->GetName()]->SetDirectory(nullptr);
        sum[h->GetName()]->Reset();
        names.push_back(h->GetName());
      }
      sum[h->GetName()]->Add(h, scale);
    }
    f->Close();
  }

  const TString outfile = histdir + "/" + l + "_weighted_hists.root";
  TFile * fout = TFile::Open(outfile, "RECREATE");
  if (!fout || fout->IsZombie()) { printf("add_MC_hists: cannot create %s\n", outfile.Data()); return; }
  for (auto & n : names) {
    sum[n]->GetYaxis()->SetTitle("#sigma per bin [pb]");
    sum[n]->Write(n);
  }
  TNamed("lane", l.Data()).Write();
  TNamed("sigma_ref_pb", embedded ? "per-event weights (embedded)" : Form("%.10g", sigmaRef[l])).Write();
  TNamed("normalization", embedded ? "sum_s h_s (pb per bin); h_s filled with the per-event cross section in its truth window" : "sigma_ref * sum_s h_s / N_s (pb per bin); h_s filled with w_event for w_active == 1").Write();
  TNamed("samples", report.Data()).Write();
  fout->Close();
  printf("add_MC_hists: %s, %s, %zu samples:\n%s", lane, embedded ? "per-event weights, scale 1" : Form("sigma_ref = %g pb", sigmaRef[l]), samples.size(), report.Data());
  printf("add_MC_hists: wrote %s (%zu histograms)\n", outfile.Data(), names.size());
}
