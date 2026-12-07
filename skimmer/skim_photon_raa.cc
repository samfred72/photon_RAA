// skim_photon_raa: photon-RAA skim of the collaborator_v3 RecoilJets trees (RJEventTreeV1).
//
// Input : a text file listing part-*.root files (eventTree + meta/ in each).
// Output: one ROOT file with
//   photonTree  every branch kept by the branch-pattern file, for events that have a
//               reconstructed photon (pho), a UE-subtracted photon (phosub), or a truth
//               photon with pT >= --truth-min. Events are copied whole, so all
//               cross-collection indices stay valid.
//   exposure    a few slim branches for EVERY input event (including the minimum-bias
//               rejected exposure rows), for event counting and normalization.
//   scalers     one row per input file: min and max of the cumulative GL1 raw/live/scaled
//               scalers (64 bits each), for luminosity bookkeeping.
//   hists/      quick-look event counts.
//   meta/       the small meta strings of the first input file (definitions, codes,
//               trigger names, conditions), plus the list of inputs.
//
// Build: g++ -O2 -o skim_photon_raa skim_photon_raa.cc $(root-config --cflags --libs) -lTreePlayer

#include <TChain.h>
#include <TDirectory.h>
#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TKey.h>
#include <TLeaf.h>
#include <TObjString.h>
#include <TRegexp.h>
#include <TROOT.h>
#include <TString.h>
#include <TTree.h>

#include <cmath>
#include <cstdint>
#include <cstring>
#include <memory>
#include <fstream>
#include <iostream>
#include <set>
#include <string>
#include <vector>

namespace
{
int fail(const std::string &msg)
{
  std::cerr << "skim_photon_raa: ERROR: " << msg << std::endl;
  return 1;
}

// Keep ~12 mantissa bits of a float: about 2.4e-4 relative precision, which is far
// below the vertex resolution, and lets the exposure tree compress well.
float truncate_float(double v)
{
  if (!std::isfinite(v)) return static_cast<float>(v);
  float f = static_cast<float>(v);
  uint32_t u;
  std::memcpy(&u, &f, sizeof u);
  u &= 0xFFFFF800u;  // clear the low 11 of 23 mantissa bits
  std::memcpy(&f, &u, sizeof f);
  return f;
}

struct Pattern
{
  bool keep;
  TString glob;
};

std::vector<Pattern> read_patterns(const std::string &path)
{
  std::vector<Pattern> out;
  std::ifstream in(path);
  std::string line;
  while (std::getline(in, line))
  {
    TString s(line.c_str());
    s = s.Strip(TString::kBoth);
    if (s.IsNull() || s.BeginsWith("#")) continue;
    bool keep = true;
    if (s.BeginsWith("+")) s.Remove(0, 1);
    else if (s.BeginsWith("-"))
    {
      keep = false;
      s.Remove(0, 1);
    }
    out.push_back({keep, s.Strip(TString::kBoth)});
  }
  return out;
}

bool glob_match(const TString &name, const TString &glob)
{
  TRegexp re(glob, kTRUE);
  Ssiz_t len = 0;
  return re.Index(name, &len) == 0 && len == name.Length();
}

void copy_meta(TFile *first, TDirectory *outdir, const std::vector<std::string> &inputs)
{
  // Large or per-file provenance strings are skipped; everything else is small.
  const std::set<std::string> skip = {"consolidation", "scientific_definitions", "native_source_ancestry",
                                      "native_source_witness", "job", "source"};
  outdir->cd();
  if (auto *meta = dynamic_cast<TDirectory *>(first->Get("meta")))
  {
    for (auto *k : *meta->GetListOfKeys())
    {
      auto *key = static_cast<TKey *>(k);
      if (skip.count(key->GetName())) continue;
      if (std::string(key->GetClassName()) != "TObjString") continue;
      if (auto *s = dynamic_cast<TObjString *>(key->ReadObj())) s->Write(key->GetName());
    }
  }
  TString list;
  for (const auto &f : inputs) list += (f + "\n").c_str();
  TObjString(list).Write("skim_inputs");
}
}  // namespace

int main(int argc, char **argv)
{
  std::string listFile, outFile, branchFile, lane = "unknown", group = "unknown";
  double truthMin = 5.0;
  for (int i = 1; i < argc; ++i)
  {
    std::string a = argv[i];
    auto next = [&]() -> std::string { return (i + 1 < argc) ? argv[++i] : ""; };
    if (a == "--list") listFile = next();
    else if (a == "--out") outFile = next();
    else if (a == "--branches") branchFile = next();
    else if (a == "--lane") lane = next();
    else if (a == "--group") group = next();
    else if (a == "--truth-min") truthMin = std::stod(next());
    else return fail("unknown argument " + a);
  }
  if (listFile.empty() || outFile.empty() || branchFile.empty())
    return fail("usage: skim_photon_raa --list files.txt --out out.root --branches branches.txt [--lane L --group G --truth-min 5]");

  gROOT->SetBatch(true);

  // ---------------- inputs ----------------
  std::vector<std::string> inputs;
  {
    std::ifstream in(listFile);
    std::string l;
    while (std::getline(in, l))
      if (!l.empty() && l[0] != '#') inputs.push_back(l);
  }
  if (inputs.empty()) return fail("no inputs in " + listFile);

  auto chainPho = std::make_unique<TChain>("eventTree");
  TChain &chain = *chainPho;
  std::vector<Long64_t> perFileEntries;
  for (const auto &f : inputs)
  {
    std::unique_ptr<TFile> tf(TFile::Open(f.c_str(), "READ"));
    if (!tf || tf->IsZombie()) return fail("cannot open " + f);
    auto *t = dynamic_cast<TTree *>(tf->Get("eventTree"));
    if (!t) return fail("no eventTree in " + f);
    perFileEntries.push_back(t->GetEntries());
    chain.Add(f.c_str());
  }
  Long64_t nIn = 0;
  for (auto n : perFileEntries) nIn += n;

  // ---------------- branch selection ----------------
  auto patterns = read_patterns(branchFile);
  if (patterns.empty()) return fail("no patterns in " + branchFile);
  chain.LoadTree(0);
  TTree *t0 = chain.GetTree();
  std::set<std::string> keep;
  for (auto *o : *t0->GetListOfBranches())
  {
    TString name = o->GetName();
    bool k = false;
    for (const auto &p : patterns)
      if (glob_match(name, p.glob)) k = p.keep;
    if (k) keep.insert(name.Data());
  }
  for (const auto &p : patterns)
  {
    if (!p.keep) continue;
    bool any = false;
    for (auto *o : *t0->GetListOfBranches()) any |= glob_match(o->GetName(), p.glob);
    if (!any) std::cerr << "skim_photon_raa: warning: pattern matches no branch: " << p.glob << std::endl;
  }
  // add the counter branch of every kept array
  std::set<std::string> counters;
  for (const auto &b : keep)
  {
    auto *br = t0->GetBranch(b.c_str());
    for (auto *lo : *br->GetListOfLeaves())
      if (auto *lc = static_cast<TLeaf *>(lo)->GetLeafCount()) counters.insert(lc->GetBranch()->GetName());
  }
  keep.insert(counters.begin(), counters.end());
  for (const char *need : {"n_pho_et", "n_phosub_et", "truthpho_pt", "n_truthpho_pt"})
    if (!keep.count(need)) return fail(std::string("selection branch not kept: ") + need);
  std::cout << "skim_photon_raa: keeping " << keep.size() << " of " << t0->GetListOfBranches()->GetEntries()
            << " branches" << std::endl;

  // ---------------- output ----------------
  std::unique_ptr<TFile> out(TFile::Open(outFile.c_str(), "RECREATE", "", 505));  // ZSTD level 5
  if (!out || out->IsZombie()) return fail("cannot create " + outFile);

  // ---- photonTree ----
  chain.SetBranchStatus("*", 0);
  for (const auto &b : keep) chain.SetBranchStatus(b.c_str(), 1);
  TString sel = Form("n_pho_et>0 || n_phosub_et>0 || Sum$(truthpho_pt>=%g)>0", truthMin);
  out->cd();
  TTree *pho = chain.CopyTree(sel);
  if (!pho) return fail("CopyTree failed");
  pho->SetName("photonTree");
  pho->SetTitle(Form("photon-RAA skim of RJEventTreeV1; selection: %s", sel.Data()));
  pho->Write("photonTree", TObject::kOverwrite);
  out->Delete("eventTree;*");  // autosave cycles written under the clone's original name
  const Long64_t nPho = pho->GetEntries();
  // Destroy the source chain while its clone (owned by the output file) is still alive,
  // so that ROOT detaches the clone cleanly.
  chainPho.reset();

  // ---- exposure + scalers: one pass over slim branches, on a fresh chain ----
  TChain chain2("eventTree");
  for (const auto &f : inputs) chain2.Add(f.c_str());
  chain2.SetBranchStatus("*", 0);
  Int_t run = 0, record = 0, reject = 0, status = 0, mb = 0, bunch = 0, centok = 0, vtxok = 0, npho = 0, nphosub = 0,
        embmb = 0;
  Double_t cent = 0, vtx = 0, wevt = 1, tvtx = 0;
  ULong64_t scaled = 0, live = 0, bco = 0;
  ULong64_t raw64[64], live64[64], scaled64[64];
  auto addr = [&](const char *b, void *p)
  {
    chain2.SetBranchStatus(b, 1);
    chain2.SetBranchAddress(b, p);
  };
  addr("evt_run", &run);
  addr("evt_record", &record);
  addr("evt_reject_reason", &reject);
  addr("evt_terminal_status", &status);
  addr("evt_embedded_mb_decision", &embmb);
  addr("cent_mb_decision", &mb);
  addr("cent_mb_bunch_class", &bunch);
  addr("cent_inputs_valid", &centok);
  addr("vtx_valid", &vtxok);
  addr("cent_value", &cent);
  addr("vtx_z", &vtx);
  addr("truth_vtx_z", &tvtx);
  addr("w_event", &wevt);
  addr("trig_scaled", &scaled);
  addr("trig_live", &live);
  addr("gl1_bco", &bco);
  addr("gl1_raw", raw64);
  addr("gl1_live", live64);
  addr("gl1_scaled", scaled64);
  addr("n_pho_et", &npho);
  addr("n_phosub_et", &nphosub);

  out->cd();
  auto &expo = *new TTree("exposure", "every input event, slim: for event counting and normalization");
  Int_t o_run;
  Char_t o_record, o_reject, o_status, o_mb, o_bunch, o_centok, o_vtxok, o_embmb;
  Short_t o_npho, o_nphosub;
  Float_t o_cent, o_vtx, o_w, o_tvtx;
  ULong64_t o_scaled, o_live;
  expo.Branch("run", &o_run, "run/I");
  expo.Branch("evt_record", &o_record, "evt_record/B");
  expo.Branch("evt_reject_reason", &o_reject, "evt_reject_reason/B");
  expo.Branch("evt_terminal_status", &o_status, "evt_terminal_status/B");
  expo.Branch("evt_embedded_mb_decision", &o_embmb, "evt_embedded_mb_decision/B");
  expo.Branch("cent_mb_decision", &o_mb, "cent_mb_decision/B");
  expo.Branch("cent_mb_bunch_class", &o_bunch, "cent_mb_bunch_class/B");
  expo.Branch("cent_inputs_valid", &o_centok, "cent_inputs_valid/B");
  expo.Branch("vtx_valid", &o_vtxok, "vtx_valid/B");
  expo.Branch("cent_value", &o_cent, "cent_value/F");
  expo.Branch("vtx_z", &o_vtx, "vtx_z/F");
  expo.Branch("truth_vtx_z", &o_tvtx, "truth_vtx_z/F");
  expo.Branch("w_event", &o_w, "w_event/F");
  expo.Branch("trig_scaled", &o_scaled, "trig_scaled/l");
  expo.Branch("trig_live", &o_live, "trig_live/l");
  expo.Branch("n_pho", &o_npho, "n_pho/S");
  expo.Branch("n_phosub", &o_nphosub, "n_phosub/S");

  auto &scal = *new TTree("scalers", "per input file: min/max of cumulative GL1 scalers over events with gl1_bco>0");
  Int_t s_run, s_file;
  Long64_t s_entries, s_entries_bco;
  ULong64_t s_bco_min, s_bco_max;
  ULong64_t s_raw_min[64], s_raw_max[64], s_live_min[64], s_live_max[64], s_scaled_min[64], s_scaled_max[64];
  char s_path[4096];
  scal.Branch("run", &s_run, "run/I");
  scal.Branch("file_index", &s_file, "file_index/I");
  scal.Branch("path", s_path, "path/C");
  scal.Branch("entries", &s_entries, "entries/L");
  scal.Branch("entries_with_bco", &s_entries_bco, "entries_with_bco/L");
  scal.Branch("bco_min", &s_bco_min, "bco_min/l");
  scal.Branch("bco_max", &s_bco_max, "bco_max/l");
  scal.Branch("raw_min", s_raw_min, "raw_min[64]/l");
  scal.Branch("raw_max", s_raw_max, "raw_max[64]/l");
  scal.Branch("live_min", s_live_min, "live_min[64]/l");
  scal.Branch("live_max", s_live_max, "live_max[64]/l");
  scal.Branch("scaled_min", s_scaled_min, "scaled_min[64]/l");
  scal.Branch("scaled_max", s_scaled_max, "scaled_max[64]/l");

  out->mkdir("hists")->cd();
  auto &hMB = *new TH2D("hCentVtx_MB", "evt_record==0 && cent_mb_decision==1;cent_value (%);vtx_z (cm)", 100, 0, 100, 120, -60, 60);
  auto &hAll = *new TH2D("hCentVtx_all", "all events with valid vertex;cent_value (%);vtx_z (cm)", 100, 0, 100, 120, -60, 60);
  auto &hRec = *new TH1D("hEvtRecordReject", "events by (evt_record, evt_reject_reason);code = 10*evt_record + evt_reject_reason", 40, -10.5, 29.5);
  auto &hStat = *new TH1D("hEvtTerminalStatus", "events by evt_terminal_status;evt_terminal_status", 20, -0.5, 19.5);
  auto &hW = *new TH1D("hSumW", "sum of w_event over all events (bin 1) and its count (bin 2)", 2, 0.5, 2.5);
  hMB.Sumw2(false);
  hAll.Sumw2(false);
  hRec.Sumw2(false);
  hStat.Sumw2(false);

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
    scal.Fill();
  };

  int curFile = -1;
  Long64_t nRead = 0;
  for (Long64_t i = 0; i < nIn; ++i)
  {
    if (chain2.GetEntry(i) <= 0) return fail(Form("read error at entry %lld", i));
    const int f = chain2.GetTreeNumber();
    if (f != curFile)
    {
      if (curFile >= 0) flush_scalers();
      curFile = f;
      reset_scalers(f);
    }
    ++nRead;
    s_run = run;
    if (bco > 0)
    {
      ++s_entries_bco;
      s_bco_min = std::min(s_bco_min, bco);
      s_bco_max = std::max(s_bco_max, bco);
      for (int b = 0; b < 64; ++b)
      {
        s_raw_min[b] = std::min(s_raw_min[b], raw64[b]);
        s_raw_max[b] = std::max(s_raw_max[b], raw64[b]);
        s_live_min[b] = std::min(s_live_min[b], live64[b]);
        s_live_max[b] = std::max(s_live_max[b], live64[b]);
        s_scaled_min[b] = std::min(s_scaled_min[b], scaled64[b]);
        s_scaled_max[b] = std::max(s_scaled_max[b], scaled64[b]);
      }
    }

    o_run = run;
    o_record = record;
    o_reject = reject;
    o_status = status;
    o_embmb = embmb;
    o_mb = mb;
    o_bunch = bunch;
    o_centok = centok;
    o_vtxok = vtxok;
    o_cent = static_cast<Float_t>(cent);
    o_vtx = truncate_float(vtx);
    o_tvtx = truncate_float(tvtx);
    o_w = static_cast<Float_t>(wevt);
    o_scaled = scaled;
    o_live = live;
    o_npho = static_cast<Short_t>(npho);
    o_nphosub = static_cast<Short_t>(nphosub);
    expo.Fill();

    hRec.Fill(10 * record + reject);
    hStat.Fill(status);
    hW.Fill(1, wevt);
    hW.Fill(2);
    if (vtxok == 1 && std::isfinite(vtx))
    {
      const double c = std::isfinite(cent) ? cent + 0.5 : -1;  // cent_value is a lower edge
      hAll.Fill(c, vtx);
      if (record == 0 && mb == 1) hMB.Fill(c, vtx);
    }
  }
  if (curFile >= 0) flush_scalers();
  if (nRead != nIn) return fail(Form("read %lld of %lld entries", nRead, nIn));

  out->cd();
  expo.Write("", TObject::kOverwrite);
  scal.Write("", TObject::kOverwrite);
  out->cd("hists");
  hMB.Write();
  hAll.Write();
  hRec.Write();
  hStat.Write();
  hW.Write();

  {
    std::unique_ptr<TFile> first(TFile::Open(inputs.front().c_str(), "READ"));
    auto *md = out->mkdir("meta");
    copy_meta(first.get(), md, inputs);
    md->cd();
    TObjString(Form("{\"lane\":\"%s\",\"group\":\"%s\",\"input_files\":%zu,\"input_entries\":%lld,"
                    "\"photonTree_entries\":%lld,\"photonTree_selection\":\"%s\",\"branches_kept\":%zu}",
                    lane.c_str(), group.c_str(), inputs.size(), nIn, nPho, sel.Data(), keep.size()))
        .Write("skim_info");
  }
  out->Close();

  std::cout << "skim_photon_raa: " << lane << "/" << group << ": " << inputs.size() << " files, " << nIn
            << " events, photonTree " << nPho << ", exposure " << nRead << std::endl;
  return 0;
}
