// compare_outputs.C — compares two ROOT files histogram by histogram (every TH1, TH2 and TH3, in every directory).
// For each histogram of <a>: present in <b>, same binning, every bin content and error equal within a relative
// tolerance (default 0: identical). Histograms only in <b> are listed too. The last line is
//   RESULT: IDENTICAL   or   RESULT: <n> DIFFERENT
// which run/validate.csh reads.
// Options: only = comma-separated name prefixes (compare only those histograms of <a>; "" = all), contentsOnly = 1 to
// compare the bin contents and not the errors.
//
// Usage: root -l -b -q 'tools/compare_outputs.C("<a.root>","<b.root>",1e-9)'
//        root -l -b -q 'tools/compare_outputs.C("<a.root>","<b.root>",1e-5,0,"h_purity_,h_leak_",1)'

#include <TDirectory.h>
#include <TFile.h>
#include <TH1.h>
#include <TKey.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <memory>
#include <set>
#include <sstream>
#include <string>
#include <vector>

namespace cmpout {
int nCompared = 0, nDiff = 0, nMissing = 0;
std::set<std::string> seenA;
std::vector<std::string> prefixes;
bool contentsOnly = false;
bool selected(const std::string& name)
{
  if (prefixes.empty()) return true;
  for (const auto& p : prefixes)
    if (name.rfind(p, 0) == 0) return true;
  return false;
}

double relDiff(double x, double y)
{
  if (x == y) return 0;
  const double s = std::max(std::fabs(x), std::fabs(y));
  return s > 0 ? std::fabs(x - y) / s : 0;
}

void walk(TDirectory* a, TDirectory* b, const std::string& path, double tol, int verbose)
{
  TIter next(a->GetListOfKeys());
  while (TKey* k = (TKey*)next()) {
    const std::string name = k->GetName();
    const std::string full = path.empty() ? name : path + "/" + name;
    TObject* oa = k->ReadObj();
    if (auto* da = dynamic_cast<TDirectory*>(oa)) {
      auto* db = b ? dynamic_cast<TDirectory*>(b->Get(name.c_str())) : nullptr;
      if (!db) { std::cout << "  only in A (directory): " << full << "\n"; ++nMissing; continue; }
      walk(da, db, full, tol, verbose);
      continue;
    }
    auto* ha = dynamic_cast<TH1*>(oa);
    if (!ha || seenA.count(full) || !selected(name)) continue;
    seenA.insert(full);
    auto* hb = dynamic_cast<TH1*>(b->Get(name.c_str()));
    if (!hb) { std::cout << "  only in A: " << full << "\n"; ++nMissing; continue; }
    ++nCompared;
    if (ha->GetNcells() != hb->GetNcells() || ha->GetNbinsX() != hb->GetNbinsX()) {
      std::cout << "  DIFFERENT binning: " << full << "\n";
      ++nDiff;
      continue;
    }
    double worst = 0;
    int worstBin = -1;
    for (int i = 0; i < ha->GetNcells(); ++i) {
      const double dc = relDiff(ha->GetBinContent(i), hb->GetBinContent(i));
      const double d = contentsOnly ? dc : std::max(dc, relDiff(ha->GetBinError(i), hb->GetBinError(i)));
      if (d > worst) { worst = d; worstBin = i; }
    }
    if (worst > tol) {
      ++nDiff;
      std::cout << Form("  DIFFERENT: %-45s largest relative difference %.3g (cell %d: %.10g vs %.10g)\n", full.c_str(), worst, worstBin,
                        ha->GetBinContent(worstBin), hb->GetBinContent(worstBin));
    } else if (verbose) {
      std::cout << "  same: " << full << "\n";
    }
  }
}

void onlyInB(TDirectory* b, TDirectory* a, const std::string& path)
{
  TIter next(b->GetListOfKeys());
  while (TKey* k = (TKey*)next()) {
    const std::string name = k->GetName();
    const std::string full = path.empty() ? name : path + "/" + name;
    TObject* ob = k->ReadObj();
    if (auto* db = dynamic_cast<TDirectory*>(ob)) {
      auto* da = a ? dynamic_cast<TDirectory*>(a->Get(name.c_str())) : nullptr;
      onlyInB(db, da, full);
      continue;
    }
    if (dynamic_cast<TH1*>(ob) && !seenA.count(full) && selected(name)) { std::cout << "  only in B: " << full << "\n"; ++nMissing; }
  }
}
}  // namespace cmpout

void compare_outputs(const char* fileA, const char* fileB, double tol = 0, int verbose = 0, const char* only = "", int contentsOnly = 0)
{
  TH1::AddDirectory(false);
  cmpout::contentsOnly = contentsOnly != 0;
  if (only && only[0]) {
    std::stringstream ss(only);
    for (std::string item; std::getline(ss, item, ',');) if (!item.empty()) cmpout::prefixes.push_back(item);
  }
  std::unique_ptr<TFile> a(TFile::Open(fileA)), b(TFile::Open(fileB));
  if (!a || a->IsZombie() || !b || b->IsZombie()) { std::cout << "ERROR: cannot open " << fileA << " or " << fileB << "\nRESULT: 1 DIFFERENT\n"; return; }
  std::cout << "A: " << fileA << "\nB: " << fileB << "\nrelative tolerance " << tol << (cmpout::contentsOnly ? ", contents only" : "")
            << (cmpout::prefixes.empty() ? "" : std::string(", histograms starting with ") + only) << "\n";
  cmpout::walk(a.get(), b.get(), "", tol, verbose);
  cmpout::onlyInB(b.get(), a.get(), "");
  std::cout << "histograms compared " << cmpout::nCompared << ", different " << cmpout::nDiff << ", in one file only " << cmpout::nMissing << "\n";
  const int bad = cmpout::nDiff + cmpout::nMissing;
  if (bad == 0) std::cout << "RESULT: IDENTICAL\n";
  else std::cout << "RESULT: " << bad << " DIFFERENT\n";
}
