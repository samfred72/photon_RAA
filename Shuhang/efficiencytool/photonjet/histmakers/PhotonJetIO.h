// Small job setup and ROOT output handling.
#pragma once
#include "PhotonJetHistograms.h"
#include "PhotonJetReader.h"
#include "PhotonJetSelection.h"
#include "../../TruthVertexReweightLoader.h"
#include <TF1.h>
#include <iostream>
#include <TFile.h>
#include <TObjString.h>
#include <TString.h>
#include <TSystem.h>
#include <filesystem>
#include <fstream>
#include <memory>
#include <set>
#include <sstream>
#include <unistd.h>

namespace PJ {
inline std::string ReadText(const std::string &path)
{
    std::ifstream file(path);
    if (!file) throw std::runtime_error("cannot read " + path);
    std::ostringstream text; text << file.rdbuf();
    if (file.bad()) throw std::runtime_error("read error in " + path);
    return text.str();
}
struct ConfigFile { std::string text; YAML::Node yaml; };
inline ConfigFile ReadConfigFile(const std::string &path)
{
    static const int status = gSystem->Load("/sphenix/u/shuhang98/install/lib64/libyaml-cpp.so", "", true);
    if (status < 0) throw std::runtime_error("cannot load yaml-cpp; source the analysis environment");
    const std::string text = ReadText(path);
    return {text, YAML::Load(text)};
}
inline std::string RequiredString(const YAML::Node &node, const char *key)
{
    const std::string value = Get<std::string>(node, key, "");
    if (value.empty()) throw std::runtime_error(std::string("missing config key ") + key);
    return value;
}
inline std::unique_ptr<TFile> OpenRoot(const std::string &path, const char *mode = "READ")
{
    std::unique_ptr<TFile> file(TFile::Open(path.c_str(), mode));
    if (!file || file->IsZombie() || file->TestBit(TFile::kRecovered))
        throw std::runtime_error("cannot open intact ROOT file " + path);
    return file;
}

/////////////////////////////////////
// Input parts
/////////////////////////////////////
// A part is identified by its path, sample directory and part-NNNNNN name. The hash of the path seeds
// its response smearing, so the draws do not depend on where the file sits in a list.
struct InputPart { std::string path; UInt_t id; };
inline InputPart MakePart(const std::string &path)
{
    const std::string canonical = std::filesystem::canonical(path).string();
    return {canonical, TString(canonical.c_str()).Hash()};
}
// One path per line.
inline std::vector<InputPart> ReadParts(const std::string &list)
{
    std::istringstream input(ReadText(list));
    std::vector<InputPart> parts;
    for (std::string path; std::getline(input, path);)
        if (!path.empty()) parts.push_back(MakePart(path));
    if (parts.empty()) throw std::runtime_error("empty input list " + list);
    return parts;
}
// No input argument: the configured list of the product. Otherwise one ROOT file, or a list of them.
inline std::vector<InputPart> InputParts(const YAML::Node &photonjet, Product product, const std::string &input)
{
    std::vector<InputPart> parts;
    if (input.empty()) parts = ReadParts(RequiredString(photonjet, InputListKey(product)));
    else if (std::filesystem::path(input).extension() == ".root") parts.push_back(MakePart(input));
    else parts = ReadParts(input);
    std::set<std::string> paths;
    for (const InputPart &part : parts)
        if (!paths.insert(part.path).second) throw std::runtime_error("part listed twice: " + part.path);
    return parts;
}

/////////////////////////////////////
// Output file name and response prior
/////////////////////////////////////
// <directory>/<core>_<product>_<var_type>[.<tag>].root. An existing file is never replaced.
inline std::string OutputPath(const YAML::Node &output, const std::string &core, const std::string &product, const std::string &tag)
{
    const std::string variation = RequiredString(output, "var_type");
    const std::string name = core + "_" + product + "_" + variation + (tag.empty() ? "" : "." + tag) + ".root";
    const std::string path = (std::filesystem::path(RequiredString(output, "directory")) / name).string();
    if (std::filesystem::exists(path)) throw std::runtime_error("output already exists: " + path);
    return path;
}
inline std::unique_ptr<TF1> MakePrior(const Config &config)
{
    std::unique_ptr<TF1> prior = std::make_unique<TF1>("photonjet_prior", config.trw_formula.c_str(), config.trw_xmin, config.trw_xmax);
    prior->AddToGlobalList(false);
    if (!prior->IsValid() || prior->GetNpar() != int(config.trw_params.size()))
        throw std::runtime_error("invalid response prior formula or parameter count");
    for (size_t i = 0; i < config.trw_params.size(); ++i) prior->SetParameter(i, config.trw_params[i]);
    return prior;
}

/////////////////////////////////////
// One macro call
/////////////////////////////////////
struct Job {
    ConfigFile config_file;
    Config config;
    Product product;
    bool simulation, signal;
    std::string core, output;
    std::vector<InputPart> parts;
    std::unique_ptr<TF1> prior;   // truth-spectrum reweight of the response, signal simulation only
    struct Period { double lumi_fraction, single_fraction; std::unique_ptr<TH1> reweight; };
    std::vector<Period> periods;  // the run periods of the PPG12 blend, simulation only
    std::unique_ptr<TH1> vertex_histogram;   // photonjet.truth_vertex_weight_histogram, simulation only

    Job(const std::string &config_path, const std::string &product_name,
        const std::string &input, const std::string &tag, const std::string &core_name)
        : config_file(ReadConfigFile(config_path)), config(LoadConfig(config_file.yaml)), product(ParseProduct(product_name)),
          simulation(product != Product::Data), signal(product == Product::Signal), core(core_name)
    {
        parts = InputParts(config_file.yaml["photonjet"], product, input);
        output = OutputPath(config_file.yaml["output"], core, product_name, tag);
        if (signal && config.unfold_reweight) prior = MakePrior(config);
        for (const Config::Period &period : config.periods) {
            TH1 *reweight = simulation ? LoadTruthVertexReweight(period.reweight_file) : nullptr;
            if (simulation && !reweight) throw std::runtime_error("cannot load the truth-vertex reweight of period " + period.name);
            periods.push_back({period.lumi_fraction, period.single_fraction, std::unique_ptr<TH1>(reweight)});
        }
        if (simulation && !config.truth_vertex_weight_histogram.empty()) {
            std::unique_ptr<TFile> file = OpenRoot(config.truth_vertex_weight_histogram[0]);
            TH1 *h = dynamic_cast<TH1 *>(file->Get(config.truth_vertex_weight_histogram[1].c_str()));
            if (!h || h->GetDimension() != 1) throw std::runtime_error("no 1D histogram " + config.truth_vertex_weight_histogram[1] + " in " + config.truth_vertex_weight_histogram[0]);
            vertex_histogram.reset(static_cast<TH1 *>(h->Clone("photonjet_truth_vertex_weight")));
            vertex_histogram->SetDirectory(nullptr);
        }
    }
    // PPG12's simulation weight: the sample's cross-section ratio times, summed over the run periods,
    // the period's luminosity fraction, its single- or double-interaction fraction and the truth-vertex
    // reweight of that period. Data events have weight 1. Without periods the sample weight alone is used.
    double Weight(const Event &event) const
    {
        if (!simulation) return 1.;
        const double centrality = CentralityWeight(event.centrality);
        if (periods.empty()) return event.sample_weight * centrality * VertexWeight(event.truth_vertex_z);
        double blend = 0;
        for (const Period &period : periods) {
            const double fraction = event.double_interaction ? 1 - period.single_fraction : period.single_fraction;
            blend += period.lumi_fraction * fraction * TruthVertexWeight(period.reweight.get(), event.truth_vertex_z, event.truth_mb_vertex_z);
        }
        return event.sample_weight * blend * centrality;
    }
    // photonjet.centrality_weights_signal or _inclusive: the weight of the event's 5 % centrality slice of 0-80 %, 1 outside
    // it and without weights.
    double CentralityWeight(double centrality) const
    {
        const std::vector<double> &w = signal ? config.centrality_weights_signal : config.centrality_weights_inclusive;
        if (w.empty() || !(centrality >= 0 && centrality < 80)) return 1.;
        return w[static_cast<size_t>(centrality / 5)];
    }
    // photonjet.truth_vertex_weights: the weight of the event's truth vertex z bin, 1 outside the edges and without weights.
    // photonjet.truth_vertex_weight_histogram: the histogram interpolated at z, 0 outside its axis, as the producer.
    double VertexWeight(double z) const
    {
        if (vertex_histogram) {
            if (!std::isfinite(z)) throw std::runtime_error("simulated event without a truth vertex");
            const TAxis *axis = vertex_histogram->GetXaxis();
            return (z < axis->GetXmin() || z > axis->GetXmax()) ? 0. : vertex_histogram->Interpolate(z);
        }
        const std::vector<double> &e = config.truth_vertex_weight_edges;
        if (e.empty() || !(z >= e.front() && z < e.back())) return 1.;
        return config.truth_vertex_weights[std::upper_bound(e.begin(), e.end(), z) - e.begin() - 1];
    }
    double Prior(double pt) const { return prior ? prior->Eval(std::clamp(pt, config.trw_clamp_min, config.trw_clamp_max)) : 1.; }
};

inline void WriteText(TFile &file, const char *name, const std::string &text)
{
    file.cd();
    TObjString object(text.c_str());
    if (object.Write(name, TObject::kOverwrite) <= 0) throw std::runtime_error(std::string("cannot write ") + name);
}
// Histograms plus the configuration and the list of inputs that made them.
inline void WriteOutput(const Job &job, const HistogramList &booked)
{
    const std::filesystem::path parent = std::filesystem::path(job.output).parent_path();
    if (!parent.empty()) std::filesystem::create_directories(parent);
    const std::string temporary = job.output + ".tmp." + std::to_string(getpid());
    try {
        std::unique_ptr<TFile> file = OpenRoot(temporary, "CREATE");
        booked.Write(*file);
        WriteText(*file, "config", job.config_file.text);
        WriteText(*file, "core", job.core);
        WriteText(*file, "product", ProductName(job.product));
        std::ostringstream manifest;
        for (const InputPart &part : job.parts) manifest << part.path << '\n';
        WriteText(*file, "input_manifest", manifest.str());
        file->Close();
        if (file->TestBit(TFile::kWriteError)) throw std::runtime_error("ROOT output write failed");
        // Publish without replacing an existing result, including another job's result.
        if (link(temporary.c_str(), job.output.c_str()) != 0) throw std::runtime_error("cannot publish " + job.output);
        std::filesystem::remove(temporary);
    } catch (...) { std::filesystem::remove(temporary); throw; }
}
inline void Fail(const std::exception &error)
{
    std::cerr << "photonjet: " << error.what() << '\n';
    gSystem->Exit(1);
}
} // namespace PJ
