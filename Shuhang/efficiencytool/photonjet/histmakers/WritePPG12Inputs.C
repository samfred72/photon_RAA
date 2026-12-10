// The files PPG12's cross-section step, CalculatePhotonYield.C, reads, made from the merged spectrum outputs of
// one config and placed at the PPG12 output paths of the same config (output.data_outfile, eff_outfile and
// response_outfile, each with _<var_type>.root).
//   MC_efficiency_jet and MC_response link to the merged inclusive and signal outputs, whose names are PPG12's.
//   data_histo holds the data spectra and empty signal spectra: CalculatePhotonYield reads those in its data
//   pass, PPG12's data output books them.
//   MC_efficiency is written from the merged signal output, where two things are named differently. The
//   efficiencies are eff_<x>_cent0 here and eff_<x>_eta_0 in PPG12. The vertex efficiency is
//   h_truth_pT_vertexcut / h_truth_pT here (reconstructed vertex inside the cut, over all) and
//   h_truth_pT_vertexcut_recovtx / h_truth_pT_vertexcut in PPG12, whose truth-vertex cut is open in the
//   nominal. The MBD-hit numerators of PPG12's reference graphs and its truth spectrum without the vertex
//   reweight are not made here, they are written empty.
// A variation that changes only the cross-section step reads the spectra of xsec.spectra_var_type, as PhotonXsec.C does,
// and one that changes only the simulation reads the data spectrum of xsec.data_spectra_var_type
// (the systematic variants of scripts/make_variations.py).
// pp only: one cell, suffix 0.
#include "PhotonJetIO.h"
#include <TEfficiency.h>

namespace {
// `from` of `in` written to `out` as `to`, emptied if `empty`.
void Copy(TFile &in, TFile &out, const std::string &from, const std::string &to, bool empty = false)
{
    TObject *object = in.Get(from.c_str());
    if (!object) throw std::runtime_error("missing " + from + " in " + in.GetName());
    TObject *renamed = object->Clone(to.c_str());
    if (empty) dynamic_cast<TH1 &>(*renamed).Reset();
    if (out.WriteTObject(renamed, to.c_str()) <= 0) throw std::runtime_error("cannot write " + to);
}
void Close(TFile &file)
{
    file.Close();
    if (file.TestBit(TFile::kWriteError)) throw std::runtime_error(std::string("write error in ") + file.GetName());
}
} // namespace

void WritePPG12Inputs(const std::string &config_path)
{
    try {
        TH1::AddDirectory(false);
        const PJ::ConfigFile config = PJ::ReadConfigFile(config_path);
        const YAML::Node output = config.yaml["output"];
        const std::string variation = PJ::RequiredString(output, "var_type");
        const YAML::Node xsec = config.yaml["xsec"];
        const std::string spectra = xsec && xsec["spectra_var_type"] ? xsec["spectra_var_type"].as<std::string>() : variation;
        const std::string data_spectra = xsec && xsec["data_spectra_var_type"] ? xsec["data_spectra_var_type"].as<std::string>() : spectra;
        auto ours = [&](const std::string &product) {
            return PJ::RequiredString(output, "directory") + "/spectrum_" + product + "_" + (product == "data" ? data_spectra : spectra) + ".root";
        };
        auto theirs = [&](const char *key, const std::string &extra = "") { return PJ::RequiredString(output, key) + extra + "_" + variation + ".root"; };
        const std::vector<std::string> regions = {"h_tight_iso_cluster", "h_tight_noniso_cluster", "h_nontight_iso_cluster", "h_nontight_noniso_cluster"};

        std::filesystem::create_symlink(ours("sim_inclusive"), theirs("eff_outfile", "_jet"));
        std::filesystem::create_symlink(ours("sim_signal"), theirs("response_outfile"));

        std::unique_ptr<TFile> data = PJ::OpenRoot(ours("data")), data_out = PJ::OpenRoot(theirs("data_outfile"), "CREATE");
        Copy(*data, *data_out, "h_common_cluster_0", "h_common_cluster_0");
        for (const std::string &region : regions) {
            Copy(*data, *data_out, region + "_0", region + "_0");
            Copy(*data, *data_out, region + "_0", region + "_signal_0", true);
        }
        Close(*data_out);

        std::unique_ptr<TFile> signal = PJ::OpenRoot(ours("sim_signal")), signal_out = PJ::OpenRoot(theirs("eff_outfile"), "CREATE");
        for (const std::string x : {"reco", "iso", "id"}) Copy(*signal, *signal_out, "eff_" + x + "_cent0", "eff_" + x + "_eta_0");
        Copy(*signal, *signal_out, "h_truth_pT_0", "h_truth_pT_0");
        Copy(*signal, *signal_out, "h_truth_pT_0", "h_truth_pT_vertexcut_0");
        Copy(*signal, *signal_out, "h_truth_pT_vertexcut_0", "h_truth_pT_vertexcut_recovtx_0");
        for (const char *name : {"h_truth_pT_novtx_0", "h_truth_pT_vertexcut_mbd_cut_0", "h_truth_pT_vertexcut_mbd_north_cut_0", "h_truth_pT_vertexcut_mbd_south_cut_0"})
            Copy(*signal, *signal_out, "h_truth_pT_0", name, true);
        for (const std::string &region : regions)
            for (const std::string kind : {"_signal_0", "_notmatch_0"}) Copy(*signal, *signal_out, region + kind, region + kind);
        Close(*signal_out);
    } catch (const std::exception &error) { PJ::Fail(error); }
}
