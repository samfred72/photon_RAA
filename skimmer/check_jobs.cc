// check_jobs: report skim job status and write a resubmission list.
//
//   check_jobs <jobs_file> [--resubmit resub.txt] [--deep]
//
// A job is done when its output file exists. With --deep, each output is opened and the exposure
// tree's entries are checked against input_entries in meta/skim_info. Jobs that are neither done
// nor in the condor queue (condor_q) go to the resubmission list.
//
// Build: see build.sh

#include <TFile.h>
#include <TObjString.h>
#include <TROOT.h>
#include <TTree.h>

#include <nlohmann/json.hpp>

#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <memory>
#include <set>
#include <sstream>
#include <string>
#include <vector>

static std::set<std::string> queued_tags()
{
  std::set<std::string> tags;
  FILE *p = popen("condor_q -af Args 2>/dev/null", "r");
  if (!p) return tags;
  char buf[8192];
  while (std::fgets(buf, sizeof buf, p))
  {
    std::istringstream ss(buf);
    std::vector<std::string> w;
    for (std::string x; ss >> x;) w.push_back(x);
    if (w.size() >= 6) tags.insert(w[3]);  // codedir lane group tag listfile outfile
  }
  pclose(p);
  return tags;
}

static bool deep_ok(const std::string &path)
{
  std::unique_ptr<TFile> f(TFile::Open(path.c_str(), "READ"));
  if (!f || f->IsZombie() || f->TestBit(TFile::kRecovered)) return false;
  auto *t = dynamic_cast<TTree *>(f->Get("exposure"));
  auto *s = dynamic_cast<TObjString *>(f->Get("meta/skim_info"));
  if (!t || !s || !f->Get("photonTree")) return false;
  try
  {
    return t->GetEntries() == nlohmann::json::parse(s->GetString().Data()).at("input_entries").get<long long>();
  }
  catch (...)
  {
    return false;
  }
}

int main(int argc, char **argv)
{
  std::string jobsFile, resub;
  bool deep = false;
  for (int i = 1; i < argc; ++i)
  {
    std::string a = argv[i];
    if (a == "--resubmit" && i + 1 < argc) resub = argv[++i];
    else if (a == "--deep") deep = true;
    else if (jobsFile.empty()) jobsFile = a;
    else return std::cerr << "check_jobs: unknown argument " << a << std::endl, 1;
  }
  if (jobsFile.empty()) return std::cerr << "usage: check_jobs <jobs_file> [--resubmit resub.txt] [--deep]" << std::endl, 1;
  gROOT->SetBatch(true);

  std::ifstream in(jobsFile);
  if (!in) return std::cerr << "check_jobs: cannot read " << jobsFile << std::endl, 1;
  const auto q = queued_tags();
  std::vector<std::string> redo;
  size_t n = 0, done = 0, queued = 0, missing = 0, bad = 0;
  for (std::string line; std::getline(in, line);)
  {
    std::istringstream ss(line);
    std::string lane, group, tag, lst, outf;
    if (!(ss >> lane >> group >> tag >> lst >> outf)) continue;
    ++n;
    if (std::filesystem::exists(outf))
    {
      if (!deep || deep_ok(outf)) ++done;
      else ++bad, redo.push_back(line);
    }
    else if (q.count(tag)) ++queued;
    else ++missing, redo.push_back(line);
  }
  std::printf("%s: %zu jobs: %zu done, %zu queued, %zu missing, %zu bad\n", jobsFile.c_str(), n, done, queued, missing, bad);
  if (!resub.empty())
  {
    std::ofstream o(resub);
    for (const auto &l : redo) o << l << "\n";
    std::printf("wrote %zu jobs to %s\n", redo.size(), resub.c_str());
  }
  return 0;
}
