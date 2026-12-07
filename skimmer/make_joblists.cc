// make_joblists: build skim job lists from the collaborator_v3 RELEASE_MANIFEST.json.
//
//   make_joblists --workdir W --outdir O [--src SRC] [--lanes a,b,...] [--sim-chunk 200]
//                 [--groups g1,g2] [--max-files N]
//
// Data lanes (auau_data, pp_data): one job per run. Simulation lanes: one job per --sim-chunk parts.
// Writes under W/joblists/:
//   <lane>/<tag>.txt     input file list for each job
//   jobs_<lane>.txt      one line per job: lane group tag listfile outfile
//   jobs_all.txt         every job, in --lanes order
// and copies the manifest's nominal_analysis_exclusions to O/nominal_analysis_exclusions.json.
//
// Build: see build.sh

#include <nlohmann/json.hpp>

#include <algorithm>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <set>
#include <sstream>
#include <string>
#include <vector>

using json = nlohmann::json;
namespace fs = std::filesystem;

static std::vector<std::string> split(const std::string &s, char d)
{
  std::vector<std::string> out;
  std::stringstream ss(s);
  std::string x;
  while (std::getline(ss, x, d))
    if (!x.empty()) out.push_back(x);
  return out;
}

int main(int argc, char **argv)
{
  std::string src = "/sphenix/tg/tg01/bulk/jbennett/thesisAna/recoiljets/collaborator_v3", workdir, outdir, groupsArg;
  std::string lanesArg = "auau_data,auau_photon_embedded,auau_inclusive_embedded,pp_data,pp_photon_sim,pp_photon_di,"
                         "pp_inclusive_sim,pp_inclusive_di";
  size_t simChunk = 200, maxFiles = 0;
  for (int i = 1; i < argc; ++i)
  {
    std::string a = argv[i];
    auto next = [&]() -> std::string { return i + 1 < argc ? argv[++i] : ""; };
    if (a == "--src") src = next();
    else if (a == "--workdir") workdir = next();
    else if (a == "--outdir") outdir = next();
    else if (a == "--lanes") lanesArg = next();
    else if (a == "--sim-chunk") simChunk = std::stoul(next());
    else if (a == "--groups") groupsArg = next();
    else if (a == "--max-files") maxFiles = std::stoul(next());
    else return std::cerr << "make_joblists: unknown argument " << a << std::endl, 1;
  }
  if (workdir.empty() || outdir.empty())
    return std::cerr << "usage: make_joblists --workdir W --outdir O [--lanes ...] [--sim-chunk N] [--groups ...] [--max-files N]"
                     << std::endl,
           1;

  json man;
  {
    std::ifstream in(src + "/RELEASE_MANIFEST.json");
    if (!in) return std::cerr << "make_joblists: cannot read manifest in " << src << std::endl, 1;
    in >> man;
  }
  const auto lanes = split(lanesArg, ',');
  for (const auto &l : lanes)
    if (!man["lanes"].contains(l)) return std::cerr << "make_joblists: unknown lane " << l << std::endl, 1;
  std::set<std::string> only;
  for (const auto &g : split(groupsArg, ',')) only.insert(g);

  const fs::path jl = fs::path(workdir) / "joblists";
  fs::create_directories(jl);
  fs::create_directories(outdir);
  std::ofstream(fs::path(outdir) / "nominal_analysis_exclusions.json") << man["nominal_analysis_exclusions"].dump(1) << "\n";

  std::ofstream all(jl / "jobs_all.txt");
  size_t total = 0;
  for (const auto &lane : lanes)
  {
    const bool isData = lane == "auau_data" || lane == "pp_data";
    std::vector<const json *> groups;
    for (const auto &g : man["groups"])
      if (g["lane"] == lane && (only.empty() || only.count(g["group"].get<std::string>()))) groups.push_back(&g);
    std::sort(groups.begin(), groups.end(),
              [](const json *a, const json *b) { return (*a)["group"].get<std::string>() < (*b)["group"].get<std::string>(); });
    std::ofstream jobs(jl / ("jobs_" + lane + ".txt"));
    fs::create_directories(jl / lane);
    size_t njobs = 0;
    for (const auto *g : groups)
    {
      const std::string group = (*g)["group"], rel = (*g)["release_directory"];
      std::vector<std::string> files;
      for (const auto &p : (*g)["parts"]) files.push_back(src + "/" + rel + "/" + p["name"].get<std::string>());
      std::sort(files.begin(), files.end());
      const size_t chunk = isData ? files.size() : simChunk;
      const size_t nchunks = (files.size() + chunk - 1) / chunk;
      for (size_t ic = 0; ic < nchunks; ++ic)
      {
        size_t b = ic * chunk, e = std::min(files.size(), b + chunk);
        if (maxFiles) e = std::min(e, b + maxFiles);
        char tagbuf[256];
        if (nchunks == 1) std::snprintf(tagbuf, sizeof tagbuf, "%s", group.c_str());
        else std::snprintf(tagbuf, sizeof tagbuf, "%s_c%04zu", group.c_str(), ic);
        const std::string tag = tagbuf;
        const fs::path lst = jl / lane / (tag + ".txt");
        std::ofstream lf(lst);
        for (size_t k = b; k < e; ++k) lf << files[k] << "\n";
        const std::string outf = outdir + "/" + lane + "/" + group + "/skim_" + tag + ".root";
        const std::string line = lane + " " + group + " " + tag + " " + lst.string() + " " + outf;
        jobs << line << "\n";
        all << line << "\n";
        ++njobs;
      }
    }
    std::printf("%-26s %5zu groups %6zu jobs\n", lane.c_str(), groups.size(), njobs);
    total += njobs;
  }
  std::printf("%-26s %18zu jobs -> %s\n", "total", total, jl.c_str());
  return 0;
}
