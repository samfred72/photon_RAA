// trigeff: Au+Au photon-trigger efficiency inputs for one run of the collaborator_v3 fat trees (eventTree).
// Usage: trigeff --list <file list> --out <output.root>      (one run per list; run by run_trigeff.sh)
// Build: ./build.sh   (compiled: interpreted ROOT crashes reading these trees with a TChain)
//
// Method (PPG12 note Eq. 2): unbiased reference = the minimum-bias trigger's SCALED bit; the numerator adds the
// photon trigger's LIVE bit (which removes the photon trigger's own prescale):
//   eff(x) = N(scaled[MB] && live[photon]) / N(scaled[MB])
// MB reference: "MBD N&S >= 2, vtx < 150 cm"; photon triggers: "Photon 10 GeV + MBD NS >= 2, vtx < 150 cm" and
// "Photon 12 GeV + MBD NS >= 2, vtx < 150 cm". Bits are found BY NAME in meta/trigger_selection (they move
// between runs; the table must be identical in every file of the run). A photon trigger is filled only in runs
// where it and the MB reference are enabled (initial prescale != -1), so per-run outputs merge correctly.
// Events with trig_decision_available == 0 carry no trigger bits (and calo_max_cluster_e = NaN): skipped.
//
// x variables:
//   lead_et   leading photon-candidate cluster ET (pho_et, |pho_eta| < 0.7). The trees keep pho_* only for
//             ET >= 12 GeV in Au+Au data, so this curve starts at 12 GeV (events with none: not filled).
//   max_e     calo_max_cluster_e: highest EMCal cluster ENERGY in the event (no photon preselection, no ET
//             floor), which shows the full turn-on below 12 GeV.
// Histograms are TH2D (x, centrality): y = cent_value - 1 (percentile), invalid centrality in [-10, 0).
// Three event selections: "all" (the MB trigger's own vtx < 150 cm), "vz60" (|vtx_z| < 60 cm) and "vz10"
// (|vtx_z| < 10 cm, as histmaker.C).
// Output also holds hcount (event counts) and the tree runinfo (one row per run: bits, prescales, status).
// etaphi_<trigger>_{fired,notfired}_{vz60,vz10}: eta-phi of all stored photon clusters with ET > 15 GeV in scaled-MB
// events with |vz| < 60 or < 10 cm, split by the photon trigger live bit (TH2F, EMCal tower binning).

#include <TChain.h>
#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TH2F.h>
#include <TObjString.h>
#include <TTree.h>

#include <nlohmann/json.hpp>

#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <memory>
#include <string>
#include <vector>

int main(int argc, char **argv)
{
  std::string listfile, outfile;
  for (int i = 1; i < argc; i++)
  {
    std::string a = argv[i];
    if (a == "--list" && i + 1 < argc) listfile = argv[++i];
    else if (a == "--out" && i + 1 < argc) outfile = argv[++i];
    else return std::cerr << "usage: trigeff --list <file list> --out <output.root>" << std::endl, 2;
  }
  if (listfile.empty() || outfile.empty()) return std::cerr << "usage: trigeff --list <file list> --out <output.root>" << std::endl, 2;

  std::vector<std::string> files;
  {
    std::ifstream in(listfile);
    std::string l;
    while (std::getline(in, l)) if (!l.empty()) files.push_back(l);
  }
  if (files.empty()) return std::cerr << "trigeff: empty list " << listfile << std::endl, 1;

  // trigger table of the run, identical in every file
  std::string sel0;
  for (auto &fn : files)
  {
    std::unique_ptr<TFile> f(TFile::Open(fn.c_str()));
    if (!f || f->IsZombie()) return std::cerr << "trigeff: cannot open " << fn << std::endl, 1;
    auto *s = dynamic_cast<TObjString *>(f->Get("meta/trigger_selection"));
    if (!s) return std::cerr << "trigeff: no meta/trigger_selection in " << fn << std::endl, 1;
    if (sel0.empty()) sel0 = s->GetString().Data();
    else if (sel0 != s->GetString().Data()) return std::cerr << "trigeff: trigger table differs in " << fn << std::endl, 1;
  }
  std::vector<std::string> names;
  std::vector<long long> pre;
  try
  {
    auto j = nlohmann::json::parse(sel0);
    names = j.at("name").get<std::vector<std::string>>();
    pre = j.at("initial_prescale").get<std::vector<long long>>();
  }
  catch (std::exception &e) { return std::cerr << "trigeff: bad meta/trigger_selection: " << e.what() << std::endl, 1; }
  if (names.size() != pre.size()) return std::cerr << "trigeff: " << names.size() << " names, " << pre.size() << " prescales" << std::endl, 1;
  auto findBit = [&](const std::string &n) { for (size_t b = 0; b < names.size(); b++) if (names[b] == n) return (int)b; return -1; };
  auto enabled = [&](int b) { return b >= 0 && pre[b] != -1; };

  const std::string refName = "MBD N&S >= 2, vtx < 150 cm";
  const std::string tags[2] = {"photon10", "photon12"};
  const std::string phoNames[2] = {"Photon 10 GeV + MBD NS >= 2, vtx < 150 cm", "Photon 12 GeV + MBD NS >= 2, vtx < 150 cm"};
  const int refBit = findBit(refName);
  int phoBit[2], use[2];
  long long phoPre[2];
  for (int k = 0; k < 2; k++)
  {
    phoBit[k] = findBit(phoNames[k]);
    use[k] = enabled(refBit) && enabled(phoBit[k]);
    phoPre[k] = phoBit[k] >= 0 ? pre[phoBit[k]] : -2;
  }
  for (size_t b = 0; b < names.size(); b++)  // photon triggers this program does not handle
    if (names[b].rfind("Photon", 0) == 0 && enabled(b) && (int)b != phoBit[0] && (int)b != phoBit[1])
      std::cerr << "trigeff: WARNING enabled photon trigger not handled: bit " << b << " '" << names[b] << "'" << std::endl;
  int status = refBit < 0 ? 1 : !enabled(refBit) ? 2 : 0;  // 0 ok, 1 no MB reference, 2 MB reference disabled
  long long refPre = refBit >= 0 ? pre[refBit] : -2;

  // input
  TChain ch("eventTree");
  for (auto &fn : files) ch.Add(fn.c_str());
  ch.SetBranchStatus("*", 0);
  for (const char *b : {"evt_run", "trig_scaled", "trig_live", "trig_decision_available", "vtx_z", "cent_value",
                        "calo_max_cluster_e", "n_pho_et", "pho_et", "n_pho_eta", "pho_eta", "n_pho_phi", "pho_phi"})
    ch.SetBranchStatus(b, 1);
  const int maxPho = std::max(1, (int)ch.GetMaximum("n_pho_et"));
  std::vector<Double_t> phoEt(maxPho + 1), phoEta(maxPho + 1), phoPhi(maxPho + 1);
  Int_t evtRun = 0, nPho = 0, nPhoEta = 0, nPhoPhi = 0;
  ULong64_t scaledBits = 0, liveBits = 0;
  UInt_t avail = 0;
  Double_t vz = 0, cent = 0, maxE = 0;
  ch.SetBranchAddress("evt_run", &evtRun);
  ch.SetBranchAddress("trig_scaled", &scaledBits);
  ch.SetBranchAddress("trig_live", &liveBits);
  ch.SetBranchAddress("trig_decision_available", &avail);
  ch.SetBranchAddress("vtx_z", &vz);
  ch.SetBranchAddress("cent_value", &cent);
  ch.SetBranchAddress("calo_max_cluster_e", &maxE);
  ch.SetBranchAddress("n_pho_et", &nPho);
  ch.SetBranchAddress("n_pho_eta", &nPhoEta);
  ch.SetBranchAddress("pho_et", phoEt.data());
  ch.SetBranchAddress("pho_eta", phoEta.data());
  ch.SetBranchAddress("n_pho_phi", &nPhoPhi);
  ch.SetBranchAddress("pho_phi", phoPhi.data());

  // output
  TFile *fout = TFile::Open(outfile.c_str(), "RECREATE");
  if (!fout || fout->IsZombie()) return std::cerr << "trigeff: cannot create " << outfile << std::endl, 1;
  const char *vars[2] = {"lead_et", "max_e"};
  const char *xt[2] = {"leading photon-candidate cluster #it{E}_{T} [GeV]", "highest EMCal cluster #it{E} [GeV]"};
  const int nx[2] = {100, 200};
  const int nSel = 3;
  const char *evs[nSel] = {"all", "vz60", "vz10"};
  TH2D *hden[2][2][nSel], *hnum[2][2][nSel];  // [trigger][variable][event selection]
  for (int k = 0; k < 2; k++)
    for (int v = 0; v < 2; v++)
      for (int s = 0; s < nSel; s++)
      {
        hden[k][v][s] = new TH2D(Form("den_%s_%s_%s", tags[k].c_str(), vars[v], evs[s]),
                                 Form("scaled[MB];%s;centrality [%%]", xt[v]), nx[v], 0, 50, 11, -10, 100);
        hnum[k][v][s] = new TH2D(Form("num_%s_%s_%s", tags[k].c_str(), vars[v], evs[s]),
                                 Form("scaled[MB] && live[%s];%s;centrality [%%]", tags[k].c_str(), xt[v]), nx[v], 0, 50, 11, -10, 100);
      }
  // eta-phi of every stored photon cluster with ET > kMapEt in scaled-MB events (|vz| < 60 or < 10 cm), split by
  // whether the photon trigger fired (live bit). Binning = EMCal towers (96 x 256).
  const double kMapEt = 15;
  const char *mapSel[2] = {"vz60", "vz10"};
  const int mapCut[2] = {60, 10};
  TH2F *hmap[2][2][2];  // [trigger][0 = not fired, 1 = fired][0 = vz60, 1 = vz10]
  for (int k = 0; k < 2; k++)
    for (int f = 0; f < 2; f++)
      for (int m = 0; m < 2; m++)
        hmap[k][f][m] = new TH2F(Form("etaphi_%s_%s_%s", tags[k].c_str(), f ? "fired" : "notfired", mapSel[m]),
                                 Form("clusters #it{E}_{T} > %g GeV, scaled[MB] && %slive[%s], |v_{z}| < %d cm;#eta;#phi", kMapEt,
                                      f ? "" : "!", tags[k].c_str(), mapCut[m]),
                                 96, -1.1, 1.1, 256, -M_PI, M_PI);
  TH1D *hcount = new TH1D("hcount", "events;;events", 6, 0, 6);
  const char *cl[6] = {"entries", "trigger info", "scaled MB", "scaled MB, |vz|<60", "scaled MB, |vz|<10", "scaled MB, lead pho"};
  for (int i = 0; i < 6; i++) hcount->GetXaxis()->SetBinLabel(i + 1, cl[i]);

  int run = 0, nfiles = files.size(), refBitO = refBit, phoBitO[2] = {phoBit[0], phoBit[1]}, useO[2] = {use[0], use[1]};
  long long nentries = 0;
  TTree *info = new TTree("runinfo", "one row per run");
  info->Branch("run", &run);
  info->Branch("status", &status);
  info->Branch("nfiles", &nfiles);
  info->Branch("nentries", &nentries);
  info->Branch("ref_bit", &refBitO);
  info->Branch("ref_prescale", &refPre);
  for (int k = 0; k < 2; k++)
  {
    info->Branch((tags[k] + "_bit").c_str(), &phoBitO[k]);
    info->Branch((tags[k] + "_prescale").c_str(), &phoPre[k]);
    info->Branch((tags[k] + "_used").c_str(), &useO[k]);
  }
  printf("trigeff: %d files; MB '%s' bit %d prescale %lld; %s bit %d (prescale %lld, used %d); %s bit %d (prescale %lld, used %d)\n",
         nfiles, refName.c_str(), refBit, refPre, tags[0].c_str(), phoBit[0], phoPre[0], use[0], tags[1].c_str(), phoBit[1], phoPre[1], use[1]);

  const Long64_t nent = ch.GetEntries();
  for (Long64_t ie = 0; ie < nent; ie++)
  {
    if (ch.GetEntry(ie) <= 0) return std::cerr << "trigeff: read error at entry " << ie << std::endl, 1;
    ++nentries;
    hcount->Fill(0.5);
    if (run == 0) run = evtRun;
    if (avail == 0) continue;
    hcount->Fill(1.5);
    if (status != 0 || !((scaledBits >> refBit) & 1ULL)) continue;
    hcount->Fill(2.5);
    const bool v60 = std::fabs(vz) < 60;
    const bool v10 = std::fabs(vz) < 10;
    if (v60) hcount->Fill(3.5);
    if (v10) hcount->Fill(4.5);
    const bool sel[nSel] = {true, v60, v10};
    const double c = (std::isfinite(cent) && cent >= 1) ? cent - 1 : -5;  // cent_value b covers [b-1, b)
    if (nPho != nPhoEta || nPho != nPhoPhi || nPho > maxPho) return std::cerr << "trigeff: bad photon array sizes " << nPho << " " << nPhoEta << std::endl, 1;
    double lead = -1;
    for (int i = 0; i < nPho; i++) if (std::fabs(phoEta[i]) < 0.7 && phoEt[i] > lead) lead = phoEt[i];
    if (lead > 0) hcount->Fill(5.5);
    const double x[2] = {lead, maxE};
    for (int k = 0; k < 2; k++)
    {
      if (!use[k]) continue;
      const bool fired = (liveBits >> phoBit[k]) & 1ULL;
      for (int v = 0; v < 2; v++)
      {
        if (!std::isfinite(x[v]) || !(x[v] > 0)) continue;
        for (int s = 0; s < nSel; s++)
        {
          if (!sel[s]) continue;
          hden[k][v][s]->Fill(x[v], c);
          if (fired) hnum[k][v][s]->Fill(x[v], c);
        }
      }
      for (int m = 0; m < 2; m++)
        if (m == 0 ? v60 : v10)
          for (int i = 0; i < nPho; i++)
            if (phoEt[i] > kMapEt) hmap[k][fired ? 1 : 0][m]->Fill(phoEta[i], phoPhi[i]);
    }
  }
  info->Fill();
  const double nMB = hcount->GetBinContent(3), nLead = hcount->GetBinContent(6);  // read before Close() deletes them
  fout->Write();
  fout->Close();
  printf("trigeff: run %d, %lld entries, %g scaled MB, %g with a photon candidate; wrote %s\n", run, nentries, nMB, nLead,
         outfile.c_str());
  return 0;
}
