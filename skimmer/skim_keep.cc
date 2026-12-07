// skim_keep: skim of the collaborator_v3 RecoilJets trees (RJEventTreeV1) to the values listed in keep.txt.
//
//   skim_keep --list files.txt --out out.root [--min-pt 10]
//
// Input : a text file listing part-*.root files of ONE group (a data run or a simulation chunk).
// Output: one ROOT file with
//   skimTree   one entry per kept event: reconstructed (evt_record == 0; Au+Au MB-rejected exposure rows are
//              dropped) AND with at least one reco cluster with pT > --min-pt (default 10 GeV) OR, in simulation,
//              at least one truth photon with pT > --min-pt. Every cluster and truth photon of a kept event is
//              written, including those below the threshold. Dropped events are counted in hEvents only.
//     RunNumber            I        evt_run                                          (data only)
//     ScaledTriggerVector  O[64]    bit b of trig_scaled                             (data only)
//     LiveTriggerVector    O[64]    bit b of trig_live                               (data only)
//     mbd_vz               F        vtx_z (cm); NaN when vtx_valid == 0 (about a quarter of p+p events)
//     mbd_t0               F        mbd_t0 (ns); NaN when vtx_valid == 0
//     mbd_centrality       F        cent_value: official bin b = 1..N covering percentile [b-1, b); 0 invalid,
//                                   -1 in p+p
//     cent_mb_decision     I        cent_mb_decision (Au+Au minimum-bias classifier: 1 pass, 0 fail; -1 in p+p)
//     cluster_pt           vector<float>  pho_et (GeV). Every stored cluster; the trees pre-select |eta| < 0.7,
//                                         E_T < 40 GeV, and E_T >= 12 GeV in Au+Au DATA (from ~5 GeV in p+p and sim).
//     cluster_eta, cluster_phi            pho_eta, pho_phi
//     cluster_e                           pho_et * cosh(pho_eta) (the trees store no cluster energy)
//     cluster_bdt                         pho_bdt_score (nominal photon-ID BDT; NaN if not scored)
//     cluster_npb                         pho_npb_score (PPG12 non-physics-background BDT: HIGH = real collision
//                                         cluster, LOW = beam-induced background; PPG12 keeps > 0.5; -1 if not scored)
//     cluster_iso                         isow_cone_sum for R = 0.3 (slot 2*i; NaN if the slots are missing)
//     cluster_iso04                       isow_cone_sum for R = 0.4 (slot 2*i+1; NaN if the slots are missing)
//     cluster_iabcd        vector<int>    ABCD region from the frozen classes: 0 A (pho_id_class 3 tight &
//                                         pho_iso_class 2 isolated), 1 B (tight & 0 non-isolated), 2 C (1 non-tight
//                                         & isolated), 3 D (non-tight & non-isolated), -1 any other class code
//     truth_photon_pt, _eta, _phi         truthpho_pt, truthpho_eta, truthpho_phi            (simulation only)
//     truth_photon_e                      truthpho_pt * cosh(truthpho_eta)                   (simulation only)
//     truth_photon_iso                    truthpho_truth_isolation_r03 (GeV)                 (simulation only)
//     truth_vz             F        truth_vtx_z (cm): generated primary vertex z      (simulation only, if present)
//     truth_mbvz           F        truth_mbvtx_z (cm): second (minimum-bias) vertex of double-interaction
//                                   samples; whatever the producer stores otherwise   (simulation only, if present)
//                                   Added 2026-12-03 for the p+p vertex-finding efficiency (truth-vertex reweight).
//     w_event              D        w_event: PPG12 event weight slice*vertex*sidi*period    (simulation only)
//                                   (slice = sigma_sample / reference sigma, from meta/job "ppg12_weights")
//     w_active             I        ppg12_weight_active_state: 1 when w_event applies. 0 for every event outside
//                                   its sample's leading-truth-pT window (and for in-window events with no PPG12
//                                   photon candidate); w_event is then a placeholder 1, so such events get
//                                   weight 0 when samples are combined. Always 0 in embedded Au+Au (no weights).
//   scalers    (data only) one row per input part file, over ALL its events (before any selection): min and max
//              of the cumulative GL1 raw/live/scaled scalers (64 bits each) and of gl1_bco, over events with
//              gl1_bco > 0. Same layout as skim_photon_raa's scalers tree (qa/pp_lumi.C reads it); for a run, the
//              counts are max over its files minus min over its files.
//   hEvents    bin 1 input events, bin 2 dropped (evt_record != 0), bin 3 dropped (nothing above --min-pt), bin 4 written
//   hevents_good, hevents_mb, hevents_ph   (data only) event counts for normalization, filled from EVERY input event
//              before the --min-pt selection: good events (evt_record == 0 && vtx_valid == 1, plus
//              cent_mb_decision == 1 in Au+Au), and of those the ones with the scaled MB bit (hevents_mb) or the
//              scaled photon-trigger bit (hevents_ph). TH2D of centrality percentile (x = cent_value - 1; p+p and
//              invalid centrality at x = -0.5, in [-1, 0)) vs |vtx_z| (y, 1 cm bins in [0, 60), overflow beyond),
//              the same layout as src/slimmer's hevents_*, so class and vertex-window counts are integrals.
//              The bits are found by name in meta/trigger_selection, preferring bits enabled in the run:
//                Au+Au MB "MBD N&S >= 2, vtx < 10 cm";  photon "Photon 12 GeV + MBD NS >= 2, vtx < 150 cm" or
//                      "Photon 12 GeV + MBD NS >= 2"
//                p+p   MB "MBD N&S >= 1, vtx < 10 cm" or "MBD N&S >= 1";  photon "Photon 4 GeV + MBD NS >= 1" or
//                      "Photon 4 GeV, MBD N&S >= 1"
//              The bit numbers and names used are in meta/skim_info (-1: not in this run; histogram empty).
//   meta/      skim_info (JSON: inputs, counts, kind, trigger bits), source, trigger_selection and trigger_run_info
//              of the first input (the trigger bit names, which change between runs), skim_inputs (input file list)
//
// Data or simulation is read from meta/source ("dataset": isAuAu, isPP = data; isSim*, isSimEmbedded* = sim,
// including the inclusive-jet samples isSimInclusive and isSimEmbeddedInclusive).
//
// Build: see build.sh

#include <TChain.h>
#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TObjString.h>
#include <TROOT.h>
#include <TTree.h>
#include <TTreeReader.h>
#include <TTreeReaderArray.h>
#include <TTreeReaderValue.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <memory>
#include <string>
#include <vector>

namespace
{
int fail(const std::string &msg)
{
  std::cerr << "skim_keep: ERROR: " << msg << std::endl;
  return 1;
}

std::string meta_string(TFile &f, const char *key)
{
  auto *s = dynamic_cast<TObjString *>(f.Get(Form("meta/%s", key)));
  return s ? s->GetString().Data() : "";
}

// "dataset":"<value>" from the meta/source JSON
std::string dataset_of(const std::string &source)
{
  const std::string k = "\"dataset\":\"";
  const size_t a = source.find(k);
  if (a == std::string::npos) return "";
  const size_t b = source.find('"', a + k.size());
  return b == std::string::npos ? "" : source.substr(a + k.size(), b - a - k.size());
}

std::string json_escape(const std::string &s)
{
  std::string o;
  for (char c : s) o += (c == '"' || c == '\\') ? std::string("\\") + c : std::string(1, c);
  return o;
}

// Body of the JSON array that follows "key":[ ... ] (no nested arrays).
std::string array_body(const std::string &j, const std::string &key)
{
  const size_t a = j.find("\"" + key + "\":[");
  if (a == std::string::npos) return "";
  const size_t s = j.find('[', a) + 1, e = j.find(']', s);
  return e == std::string::npos ? "" : j.substr(s, e - s);
}

// "name" and "initial_prescale" arrays of meta/trigger_selection (prescales cleared if the lengths differ).
void read_triggers(const std::string &j, std::vector<std::string> &names, std::vector<long long> &pre)
{
  names.clear(), pre.clear();
  const std::string nb = array_body(j, "name");
  for (size_t p = 0;;)
  {
    const size_t q0 = nb.find('"', p);
    if (q0 == std::string::npos) break;
    const size_t q1 = nb.find('"', q0 + 1);
    if (q1 == std::string::npos) break;
    names.push_back(nb.substr(q0 + 1, q1 - q0 - 1));
    p = q1 + 1;
  }
  const std::string pb = array_body(j, "initial_prescale");
  for (const char *c = pb.c_str(); *c;)
  {
    char *end;
    const long long v = std::strtoll(c, &end, 10);
    if (end == c) { ++c; continue; }
    pre.push_back(v);
    c = end;
  }
  if (pre.size() != names.size()) pre.clear();
}

// Bit of the first wanted name, preferring bits enabled in the run (initial_prescale >= 0) and exact names over
// prefixes (as src/histmaker::findBit); -1 if absent.
int find_bit(const std::vector<std::string> &names, const std::vector<long long> &pre, const std::vector<std::string> &wanted)
{
  for (int needActive = 1; needActive >= 0; --needActive)
    for (int exact = 1; exact >= 0; --exact)
      for (const auto &w : wanted)
        for (size_t i = 0; i < names.size(); ++i)
        {
          const bool match = exact ? names[i] == w : names[i].rfind(w, 0) == 0;
          const bool active = pre.empty() || pre[i] >= 0;
          if (match && (active || !needActive)) return static_cast<int>(i);
        }
  return -1;
}

TH2D *book_events(const char *name, const char *title)
{
  // y = |vz| in 1 cm bins, so |vz| < 10 and |vz| < 60 are exact bin ranges; |vz| >= 60 in the overflow
  auto *h = new TH2D(name, Form("%s;centrality percentile (p+p, invalid: [-1,0));|v_{z}| (cm)", title), 101, -1, 100, 60, 0, 60);
  h->SetDirectory(nullptr);
  return h;
}
}  // namespace

int main(int argc, char **argv)
{
  std::string listFile, outFile;
  double minPt = 10.0;
  for (int i = 1; i < argc; ++i)
  {
    const std::string a = argv[i];
    auto next = [&]() -> std::string { return (i + 1 < argc) ? argv[++i] : ""; };
    if (a == "--list") listFile = next();
    else if (a == "--out") outFile = next();
    else if (a == "--min-pt") minPt = std::stod(next());
    else return fail("unknown argument " + a);
  }
  if (listFile.empty() || outFile.empty()) return fail("usage: skim_keep --list files.txt --out out.root [--min-pt 10]");
  gROOT->SetBatch(true);

  // ---------------- inputs ----------------
  std::vector<std::string> inputs;
  {
    std::ifstream in(listFile);
    for (std::string l; std::getline(in, l);)
      if (!l.empty() && l[0] != '#') inputs.push_back(l);
  }
  if (inputs.empty()) return fail("no inputs in " + listFile);

  std::string source, trigSel, trigRun;
  {
    std::unique_ptr<TFile> first(TFile::Open(inputs.front().c_str(), "READ"));
    if (!first || first->IsZombie()) return fail("cannot open " + inputs.front());
    source = meta_string(*first, "source");
    trigSel = meta_string(*first, "trigger_selection");
    trigRun = meta_string(*first, "trigger_run_info");
  }
  const std::string dataset = dataset_of(source);
  bool sim;
  if (dataset == "isAuAu" || dataset == "isPP") sim = false;
  else if (dataset.rfind("isSim", 0) == 0) sim = true;  // isSim, isSimInclusive, isSimEmbedded, isSimEmbeddedInclusive
  else return fail("unknown meta/source dataset '" + dataset + "' in " + inputs.front());
  const bool pp = dataset == "isPP" || (sim && dataset.rfind("isSimEmbedded", 0) != 0);

  // trigger bits for the normalization histograms (data: one run per job, so one trigger table)
  int mbBit = -1, phBit = -1;
  std::vector<std::string> trigNames;
  if (!sim)
  {
    std::vector<long long> pre;
    read_triggers(trigSel, trigNames, pre);
    if (trigNames.empty()) return fail("no trigger names in meta/trigger_selection of " + inputs.front());
    mbBit = pp ? find_bit(trigNames, pre, {"MBD N&S >= 1, vtx < 10 cm", "MBD N&S >= 1"})
               : find_bit(trigNames, pre, {"MBD N&S >= 2, vtx < 10 cm"});
    phBit = pp ? find_bit(trigNames, pre, {"Photon 4 GeV + MBD NS >= 1", "Photon 4 GeV, MBD N&S >= 1"})
               : find_bit(trigNames, pre, {"Photon 12 GeV + MBD NS >= 2, vtx < 150 cm", "Photon 12 GeV + MBD NS >= 2"});
  }
  const std::string mbName = mbBit >= 0 ? trigNames[mbBit] : "", phName = phBit >= 0 ? trigNames[phBit] : "";

  TChain chain("eventTree");
  Long64_t nIn = 0;
  std::vector<Long64_t> perFileEntries;
  for (const auto &f : inputs)
  {
    std::unique_ptr<TFile> tf(TFile::Open(f.c_str(), "READ"));
    if (!tf || tf->IsZombie()) return fail("cannot open " + f);
    auto *t = dynamic_cast<TTree *>(tf->Get("eventTree"));
    if (!t) return fail("no eventTree in " + f);
    perFileEntries.push_back(t->GetEntries());
    nIn += t->GetEntries();
    chain.Add(f.c_str());
  }

  // ---------------- input branches ----------------
  TTreeReader r(&chain);
  TTreeReaderValue<Int_t> evtRecord(r, "evt_record"), mbDecision(r, "cent_mb_decision"), vtxValid(r, "vtx_valid");
  TTreeReaderValue<Double_t> vtxZ(r, "vtx_z"), t0(r, "mbd_t0"), cent(r, "cent_value");
  TTreeReaderArray<Double_t> phoEt(r, "pho_et"), phoEta(r, "pho_eta"), phoPhi(r, "pho_phi"), phoBdt(r, "pho_bdt_score"),
      phoNpb(r, "pho_npb_score"), isoSum(r, "isow_cone_sum");
  TTreeReaderArray<Int_t> idClass(r, "pho_id_class"), isoClass(r, "pho_iso_class");
  // data-only and simulation-only branches are bound only where they are written
  std::unique_ptr<TTreeReaderValue<Int_t>> run;
  std::unique_ptr<TTreeReaderValue<ULong64_t>> trigScaled, trigLive, gl1Bco;
  std::unique_ptr<TTreeReaderArray<ULong64_t>> gl1Raw, gl1Live, gl1Scaled;
  std::unique_ptr<TTreeReaderArray<Double_t>> tPt, tEta, tPhi, tIso;
  std::unique_ptr<TTreeReaderValue<Double_t>> wEvent;
  std::unique_ptr<TTreeReaderValue<Int_t>> wActive;
  std::unique_ptr<TTreeReaderValue<Double_t>> tVz, tMbVz;
  if (!sim)
  {
    run = std::make_unique<TTreeReaderValue<Int_t>>(r, "evt_run");
    trigScaled = std::make_unique<TTreeReaderValue<ULong64_t>>(r, "trig_scaled");
    trigLive = std::make_unique<TTreeReaderValue<ULong64_t>>(r, "trig_live");
    gl1Bco = std::make_unique<TTreeReaderValue<ULong64_t>>(r, "gl1_bco");
    gl1Raw = std::make_unique<TTreeReaderArray<ULong64_t>>(r, "gl1_raw");
    gl1Live = std::make_unique<TTreeReaderArray<ULong64_t>>(r, "gl1_live");
    gl1Scaled = std::make_unique<TTreeReaderArray<ULong64_t>>(r, "gl1_scaled");
  }
  else
  {
    tPt = std::make_unique<TTreeReaderArray<Double_t>>(r, "truthpho_pt");
    tEta = std::make_unique<TTreeReaderArray<Double_t>>(r, "truthpho_eta");
    tPhi = std::make_unique<TTreeReaderArray<Double_t>>(r, "truthpho_phi");
    tIso = std::make_unique<TTreeReaderArray<Double_t>>(r, "truthpho_truth_isolation_r03");
    wEvent = std::make_unique<TTreeReaderValue<Double_t>>(r, "w_event");
    wActive = std::make_unique<TTreeReaderValue<Int_t>>(r, "ppg12_weight_active_state");
    if (chain.GetBranch("truth_vtx_z")) tVz = std::make_unique<TTreeReaderValue<Double_t>>(r, "truth_vtx_z");
    if (chain.GetBranch("truth_mbvtx_z")) tMbVz = std::make_unique<TTreeReaderValue<Double_t>>(r, "truth_mbvtx_z");
  }

  // ---------------- output ----------------
  std::unique_ptr<TFile> out(TFile::Open(outFile.c_str(), "RECREATE", "", 505));  // ZSTD level 5
  if (!out || out->IsZombie()) return fail("cannot create " + outFile);
  out->cd();
  auto *t = new TTree("skimTree", "collaborator_v3 RecoilJets skim (keep.txt); see skim_keep.cc");
  Int_t o_run = 0, o_mb = 0;
  Bool_t o_scaled[64], o_live[64];
  Float_t o_vz, o_t0, o_cent;
  std::vector<float> c_pt, c_eta, c_phi, c_e, c_bdt, c_npb, c_iso, c_iso04;
  std::vector<int> c_iabcd;
  std::vector<float> p_pt, p_eta, p_phi, p_e, p_iso;
  Double_t o_w = 1;
  Int_t o_wactive = 0;
  Float_t o_tvz = NAN, o_tmbvz = NAN;
  if (!sim)
  {
    t->Branch("RunNumber", &o_run, "RunNumber/I");
    t->Branch("ScaledTriggerVector", o_scaled, "ScaledTriggerVector[64]/O");
    t->Branch("LiveTriggerVector", o_live, "LiveTriggerVector[64]/O");
  }
  t->Branch("mbd_vz", &o_vz, "mbd_vz/F");
  t->Branch("mbd_t0", &o_t0, "mbd_t0/F");
  t->Branch("mbd_centrality", &o_cent, "mbd_centrality/F");
  t->Branch("cent_mb_decision", &o_mb, "cent_mb_decision/I");
  t->Branch("cluster_pt", &c_pt);
  t->Branch("cluster_eta", &c_eta);
  t->Branch("cluster_phi", &c_phi);
  t->Branch("cluster_e", &c_e);
  t->Branch("cluster_bdt", &c_bdt);
  t->Branch("cluster_npb", &c_npb);
  t->Branch("cluster_iso", &c_iso);
  t->Branch("cluster_iso04", &c_iso04);
  t->Branch("cluster_iabcd", &c_iabcd);
  if (sim)
  {
    t->Branch("truth_photon_pt", &p_pt);
    t->Branch("truth_photon_eta", &p_eta);
    t->Branch("truth_photon_phi", &p_phi);
    t->Branch("truth_photon_e", &p_e);
    t->Branch("truth_photon_iso", &p_iso);
    t->Branch("w_event", &o_w, "w_event/D");
    t->Branch("w_active", &o_wactive, "w_active/I");
    if (tVz) t->Branch("truth_vz", &o_tvz, "truth_vz/F");
    if (tMbVz) t->Branch("truth_mbvz", &o_tmbvz, "truth_mbvz/F");
  }
  auto *hEv = new TH1D("hEvents", "events;;count", 4, 0.5, 4.5);
  hEv->SetDirectory(nullptr);
  const char *labels[4] = {"input", "dropped: evt_record != 0", "dropped: no cluster or truth photon above min pT", "written"};
  for (int b = 0; b < 4; ++b) hEv->GetXaxis()->SetBinLabel(b + 1, labels[b]);

  // ---- scalers (data): per input file, over every event
  TTree *scal = nullptr;
  Int_t s_run, s_file;
  Long64_t s_entries, s_entries_bco;
  ULong64_t s_bco_min, s_bco_max;
  ULong64_t s_raw_min[64], s_raw_max[64], s_live_min[64], s_live_max[64], s_scaled_min[64], s_scaled_max[64];
  char s_path[4096];
  if (!sim)
  {
    out->cd();
    scal = new TTree("scalers", "per input file: min/max of cumulative GL1 scalers over events with gl1_bco>0");
    scal->Branch("run", &s_run, "run/I");
    scal->Branch("file_index", &s_file, "file_index/I");
    scal->Branch("path", s_path, "path/C");
    scal->Branch("entries", &s_entries, "entries/L");
    scal->Branch("entries_with_bco", &s_entries_bco, "entries_with_bco/L");
    scal->Branch("bco_min", &s_bco_min, "bco_min/l");
    scal->Branch("bco_max", &s_bco_max, "bco_max/l");
    scal->Branch("raw_min", s_raw_min, "raw_min[64]/l");
    scal->Branch("raw_max", s_raw_max, "raw_max[64]/l");
    scal->Branch("live_min", s_live_min, "live_min[64]/l");
    scal->Branch("live_max", s_live_max, "live_max[64]/l");
    scal->Branch("scaled_min", s_scaled_min, "scaled_min[64]/l");
    scal->Branch("scaled_max", s_scaled_max, "scaled_max[64]/l");
  }
  auto reset_scalers = [&](int f)
  {
    s_file = f;
    s_run = -1;
    s_entries = perFileEntries[f];
    s_entries_bco = 0;
    s_bco_min = ~0ULL;
    s_bco_max = 0;
    for (int b = 0; b < 64; ++b)
    {
      s_raw_min[b] = s_live_min[b] = s_scaled_min[b] = ~0ULL;
      s_raw_max[b] = s_live_max[b] = s_scaled_max[b] = 0;
    }
    std::snprintf(s_path, sizeof s_path, "%s", inputs[f].c_str());
  };
  auto flush_scalers = [&]()
  {
    if (s_entries_bco == 0)
    {
      s_bco_min = 0;
      for (int b = 0; b < 64; ++b) s_raw_min[b] = s_live_min[b] = s_scaled_min[b] = 0;
    }
    scal->Fill();
  };
  int curFile = -1;

  // ---- normalization event counts (data), before the cluster / truth-photon selection
  TH2D *hGood = nullptr, *hMB = nullptr, *hPh = nullptr;
  if (!sim)
  {
    hGood = book_events("hevents_good", "good events (evt_record==0 && vtx_valid==1, + cent_mb_decision==1 in Au+Au)");
    hMB = book_events("hevents_mb", Form("good events with the scaled MB bit %d (%s)", mbBit, mbName.c_str()));
    hPh = book_events("hevents_ph", Form("good events with the scaled photon bit %d (%s)", phBit, phName.c_str()));
  }

  Long64_t nRead = 0, nRecord = 0, nNoClus = 0, nOut = 0, nIsoMissing = 0;
  while (r.Next())
  {
    ++nRead;
    if (!sim)
    {
      const int f = chain.GetTreeNumber();
      if (f != curFile)
      {
        if (curFile >= 0) flush_scalers();
        curFile = f;
        reset_scalers(f);
      }
      s_run = **run;
      const ULong64_t bco = **gl1Bco;
      if (bco > 0)
      {
        if (gl1Raw->GetSize() != 64 || gl1Live->GetSize() != 64 || gl1Scaled->GetSize() != 64)
          return fail(Form("gl1 scaler arrays are not 64 long at entry %lld", nRead - 1));
        ++s_entries_bco;
        s_bco_min = std::min(s_bco_min, bco);
        s_bco_max = std::max(s_bco_max, bco);
        for (int b = 0; b < 64; ++b)
        {
          s_raw_min[b] = std::min(s_raw_min[b], (*gl1Raw)[b]);
          s_raw_max[b] = std::max(s_raw_max[b], (*gl1Raw)[b]);
          s_live_min[b] = std::min(s_live_min[b], (*gl1Live)[b]);
          s_live_max[b] = std::max(s_live_max[b], (*gl1Live)[b]);
          s_scaled_min[b] = std::min(s_scaled_min[b], (*gl1Scaled)[b]);
          s_scaled_max[b] = std::max(s_scaled_max[b], (*gl1Scaled)[b]);
        }
      }
    }
    if (*evtRecord != 0) { ++nRecord; continue; }
    if (!sim && *vtxValid == 1 && (pp || *mbDecision == 1))
    {
      const double c = *cent;
      const double x = (!pp && std::isfinite(c) && c >= 1) ? c - 1 : -0.5;  // cent_value b covers [b-1, b)
      const double az = std::fabs(*vtxZ);
      const ULong64_t s = **trigScaled;
      hGood->Fill(x, az);
      if (mbBit >= 0 && ((s >> mbBit) & 1ULL)) hMB->Fill(x, az);
      if (phBit >= 0 && ((s >> phBit) & 1ULL)) hPh->Fill(x, az);
    }
    const size_t n = phoEt.GetSize();
    bool pass = false;
    for (size_t i = 0; !pass && i < n; ++i) pass = phoEt[i] > minPt;
    if (sim)
      for (size_t j = 0; !pass && j < tPt->GetSize(); ++j) pass = (*tPt)[j] > minPt;
    if (!pass) { ++nNoClus; continue; }

    if (!sim)
    {
      o_run = **run;
      const ULong64_t s = **trigScaled, l = **trigLive;
      for (int b = 0; b < 64; ++b) o_scaled[b] = (s >> b) & 1ULL, o_live[b] = (l >> b) & 1ULL;
    }
    o_vz = *vtxZ;
    o_t0 = *t0;
    o_cent = *cent;
    o_mb = *mbDecision;

    const bool isoOK = isoSum.GetSize() == 2 * n;  // per photon x radius (0.3, 0.4)
    if (!isoOK && n > 0) ++nIsoMissing;
    if (idClass.GetSize() != n || isoClass.GetSize() != n)
      return fail(Form("pho_id_class/pho_iso_class size differs from pho_et at entry %lld", nRead - 1));
    c_pt.resize(n), c_eta.resize(n), c_phi.resize(n), c_e.resize(n), c_bdt.resize(n), c_npb.resize(n), c_iso.resize(n);
    c_iso04.resize(n), c_iabcd.resize(n);
    for (size_t i = 0; i < n; ++i)
    {
      c_pt[i] = phoEt[i];
      c_eta[i] = phoEta[i];
      c_phi[i] = phoPhi[i];
      c_e[i] = phoEt[i] * std::cosh(phoEta[i]);
      c_bdt[i] = phoBdt[i];
      c_npb[i] = phoNpb[i];
      c_iso[i] = isoOK ? isoSum[2 * i] : NAN;
      c_iso04[i] = isoOK ? isoSum[2 * i + 1] : NAN;
      const int tight = idClass[i] == 3 ? 1 : idClass[i] == 1 ? 0 : -1;
      const int iso = isoClass[i] == 2 ? 1 : isoClass[i] == 0 ? 0 : -1;
      c_iabcd[i] = (tight < 0 || iso < 0) ? -1 : (1 - tight) * 2 + (1 - iso);  // A 0, B 1, C 2, D 3
    }
    if (sim)
    {
      const size_t m = tPt->GetSize();
      p_pt.resize(m), p_eta.resize(m), p_phi.resize(m), p_e.resize(m), p_iso.resize(m);
      for (size_t j = 0; j < m; ++j)
      {
        p_pt[j] = (*tPt)[j];
        p_eta[j] = (*tEta)[j];
        p_phi[j] = (*tPhi)[j];
        p_e[j] = (*tPt)[j] * std::cosh((*tEta)[j]);
        p_iso[j] = (*tIso)[j];
      }
      o_w = **wEvent;
      o_wactive = **wActive;
      if (tVz) o_tvz = **tVz;
      if (tMbVz) o_tmbvz = **tMbVz;
    }
    t->Fill();
    ++nOut;
  }
  if (r.GetEntryStatus() != TTreeReader::kEntryBeyondEnd && r.GetEntryStatus() != TTreeReader::kEntryNotFound)
    return fail(Form("reader stopped with status %d after %lld entries", (int)r.GetEntryStatus(), nRead));
  if (nRead != nIn) return fail(Form("read %lld of %lld entries", nRead, nIn));
  if (scal && curFile >= 0) flush_scalers();
  if (scal && scal->GetEntries() != (Long64_t)inputs.size())
    return fail(Form("scalers has %lld rows for %zu input files", scal->GetEntries(), inputs.size()));
  if (nIsoMissing) std::cerr << "skim_keep: warning: " << nIsoMissing << " events without 2 isolation slots per cluster (cluster_iso = NaN)" << std::endl;

  hEv->SetBinContent(1, nIn), hEv->SetBinContent(2, nRecord), hEv->SetBinContent(3, nNoClus), hEv->SetBinContent(4, nOut);
  out->cd();
  t->Write("", TObject::kOverwrite);
  if (scal) scal->Write("", TObject::kOverwrite);
  hEv->Write();
  for (TH2D *h : {hGood, hMB, hPh})
    if (h) h->Write();
  auto *md = out->mkdir("meta");
  md->cd();
  TObjString(Form("{\"skimmer\":\"skim_keep\",\"kind\":\"%s\",\"dataset\":\"%s\",\"min_pt_gev\":%g,\"input_files\":%zu,"
                  "\"input_entries\":%lld,\"dropped_record\":%lld,\"dropped_below_min_pt\":%lld,\"output_entries\":%lld,"
                  "\"mb_bit\":%d,\"mb_name\":\"%s\",\"photon_bit\":%d,\"photon_name\":\"%s\"}",
                  sim ? "sim" : "data", json_escape(dataset).c_str(), minPt, inputs.size(), nIn,
                  nRecord, nNoClus, nOut, mbBit, json_escape(mbName).c_str(), phBit, json_escape(phName).c_str()))
      .Write("skim_info");
  TObjString(source.c_str()).Write("source");
  if (!sim)
  {
    TObjString(trigSel.c_str()).Write("trigger_selection");
    TObjString(trigRun.c_str()).Write("trigger_run_info");
  }
  TString list;
  for (const auto &f : inputs) list += (f + "\n").c_str();
  TObjString(list).Write("skim_inputs");
  out->Close();

  std::cout << "skim_keep: " << dataset << ": " << inputs.size() << " files, " << nIn << " events, wrote " << nOut
            << " (dropped " << nRecord << " evt_record != 0, " << nNoClus << " with nothing above " << minPt << " GeV)" << std::endl;
  return 0;
}
