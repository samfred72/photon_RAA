// PPG12's own p+p signal simulation, written as a signal spectrum file that PhotonXsec.C reads through
// xsec.sim_signal_file, so the cross section is our data through our code with PPG12's simulation. The
// producer's trees reconstruct the simulation differently from PPG12's CaloWaveformSim re-simulation (photon
// ID efficiency 1-1.5 % lower, signal leakage into C up to 48 % lower in double-interaction events), which
// leaves the p+p result 1-2 % from PPG12. With this file it reproduces PPG12 to 1 %.
//   xsec.ppg12_simulation: [PPG12's MC_efficiency_<var>.root, MC_response_<var>.root]
//   xsec.sim_signal_file:  the file written here
// Renamed on the way: PPG12's eff_<x>_eta_0 are eff_<x>_cent0 here, its h_truth_pT_vertexcut (the open truth-vertex
// cut, every event) is h_truth_pT here and its h_truth_pT_vertexcut_recovtx (reconstructed vertex inside the cut) is
// h_truth_pT_vertexcut. The unfolded spectrum is divided by PPG12's eff_all (h_truth_pT_in_range = its numerator),
// PPG12's convention: the in-range truth of its response (the two halves, without the prior reweight) exceeds
// that numerator by 0.4-1.4 % at 12-32 GeV, so our in-range convention would put the result that much lower.
// pp only: one cell, suffix 0.
#include "PhotonJetIO.h"
#include <RooUnfoldResponse.h>
#include <TEfficiency.h>

namespace {
template <class T> T *Need(TFile &file, const std::string &name)
{
    T *object = dynamic_cast<T *>(file.Get(name.c_str()));
    if (!object) throw std::runtime_error("missing " + name + " in " + file.GetName());
    return object;
}
void Write(TFile &out, TObject &object, const std::string &name)
{
    if (out.WriteTObject(&object, name.c_str()) <= 0) throw std::runtime_error("cannot write " + name);
}
} // namespace

void ImportPPG12Simulation(const std::string &config_path)
{
    try {
        TH1::AddDirectory(false);
        const PJ::ConfigFile config = PJ::ReadConfigFile(config_path);
        const YAML::Node xsec = config.yaml["xsec"];
        if (!xsec || !xsec["ppg12_simulation"] || xsec["ppg12_simulation"].size() != 2 || !xsec["sim_signal_file"])
            throw std::runtime_error("the config needs xsec.ppg12_simulation [efficiency, response] and xsec.sim_signal_file");
        std::unique_ptr<TFile> eff = PJ::OpenRoot(xsec["ppg12_simulation"][0].as<std::string>());
        std::unique_ptr<TFile> resp = PJ::OpenRoot(xsec["ppg12_simulation"][1].as<std::string>());
        std::unique_ptr<TFile> out = PJ::OpenRoot(xsec["sim_signal_file"].as<std::string>(), "RECREATE");

        for (const char *region : {"h_tight_iso_cluster_signal_0", "h_tight_noniso_cluster_signal_0", "h_nontight_iso_cluster_signal_0",
                                   "h_nontight_noniso_cluster_signal_0", "h_response_full_0"})
            Write(*out, *Need<TH1>(*eff, region), region);
        TH1 *all = Need<TH1>(*eff, "h_truth_pT_vertexcut_0"), *vertex = Need<TH1>(*eff, "h_truth_pT_vertexcut_recovtx_0");
        Write(*out, *all, "h_truth_pT_0");
        Write(*out, *vertex, "h_truth_pT_vertexcut_0");
        TEfficiency eff_vertex(*vertex, *all);
        eff_vertex.SetUseWeightedEvents();
        eff_vertex.SetStatisticOption(TEfficiency::kBUniform);
        Write(*out, eff_vertex, "eff_vertex_cent0");
        for (const std::string x : {"reco", "iso", "id", "all"}) Write(*out, *Need<TEfficiency>(*eff, "eff_" + x + "_eta_0"), "eff_" + x + "_cent0");
        TEfficiency *eff_all = Need<TEfficiency>(*eff, "eff_all_eta_0");
        Write(*out, *eff_all->GetTotalHistogram()->Clone(), "h_truth_pT_selected_0");
        Write(*out, *eff_all->GetPassedHistogram()->Clone(), "h_truth_pT_identified_0");
        Write(*out, *eff_all->GetPassedHistogram()->Clone(), "h_truth_pT_in_range_0");
        Write(*out, *Need<RooUnfoldResponse>(*resp, "response_matrix_full_0"), "response_matrix_full_0");
        out->Close();
        if (out->TestBit(TFile::kWriteError)) throw std::runtime_error("write error in " + xsec["sim_signal_file"].as<std::string>());
        printf("written %s\n", xsec["sim_signal_file"].as<std::string>().c_str());
    } catch (const std::exception &error) { PJ::Fail(error); }
}
