// wp_extract.C — one working-point variant as a normal step file
// Copies every top-level histogram of <in> to <out>, taking it from wp_<variant>/ of <in> where it exists there
// (step 1 or step 7 with variants = 1), so that <out> runs through steps 6-8 unchanged.
// Variants: REF, T60, T80, I70, I90 (common/WpVariants.h).
//
// Usage: root -l -b -q 'analysis/wp_extract.C("<merged step file>","REF","<out.root>")'

#include <TDirectory.h>
#include <TFile.h>
#include <TH1.h>
#include <TKey.h>

#include <iostream>
#include <string>

void wp_extract(const char* inFile, const char* variant, const char* outFile)
{
  TFile in(inFile);
  if (in.IsZombie()) { std::cout << "ERROR: cannot open " << inFile << "\n"; return; }
  TDirectory* d = in.GetDirectory(Form("wp_%s", variant));
  if (!d) { std::cout << "ERROR: no directory wp_" << variant << " in " << inFile << "\n"; return; }
  TFile out(outFile, "RECREATE");
  int nTop = 0, nVar = 0;
  TIter next(in.GetListOfKeys());
  while (TKey* k = (TKey*)next()) {
    const std::string cls = k->GetClassName();
    if (cls.rfind("TH", 0) != 0) continue;   // histograms only (TH1D, TH2D, ...)
    TH1* h = (TH1*)d->Get(k->GetName());
    if (h) ++nVar;
    else { h = (TH1*)k->ReadObj(); ++nTop; }
    out.cd();
    h->Write(k->GetName());
  }
  out.Close();
  std::cout << "Wrote " << outFile << ": " << nVar << " histograms from wp_" << variant << ", " << nTop << " from the top level\n";
}
