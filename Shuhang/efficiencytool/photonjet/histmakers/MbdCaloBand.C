// The input of the MBD-calorimeter band (core "mbdcalo", Au+Au data and embedded simulation): the unit-count histogram of
// the total calorimeter energy against the MBD charge sum that MbdCaloCoreCut.h derive() fits, 150 x 150 bins over
// [0, 3000], with the producer's derivation selection: the minimum-bias classifier, |z| < analysis.vertex_cut (10 cm at
// the producer), stored centrality [0, 80), in data the photon trigger (analysis.trigger_used) of the configured runs, in
// simulation the sample's window.
// It is filled before any band, so the config must not apply one. DeriveMbdCaloBand.C fits the merged histograms.
#include "PhotonJetIO.h"
#include "PhotonJetHistograms.h"

void MbdCaloBand(const std::string &config_path, const std::string &product,
                 const std::string &input = "", const std::string &tag = "")
{
    try {
        PJ::Job job(config_path, product, input, tag, "mbdcalo");
        const PJ::Config &config = job.config;
        if (config.system != "auau" || !config.require_minimum_bias || config.mbd_calo_core_cut)
            throw std::runtime_error("the band input needs Au+Au with photonjet.require_minimum_bias and without photonjet.mbd_calo_core_cut");
        const PJ::BinLayout bins(config);
        PJ::HistogramList booked;
        const PJ::EventCounter counter(booked, bins);
        TH2D *charge_energy = booked.Book2D("h_mbdcalo_qe", "Band input;MBD charge sum;Total calorimeter energy [GeV]",
                                            PJ::UniformBins(150, 0, 3000), PJ::UniformBins(150, 0, 3000));
        TH1D *label = booked.Book1D("h_mbdcalo_centrality", "Band input;Stored centrality;Events", PJ::UniformBins(100, 0, 100));

        for (const PJ::InputPart &part : job.parts) {
            std::unique_ptr<TFile> file = PJ::OpenRoot(part.path);
            const std::vector<PJ::Event> events = PJ::LoadPart(*file, config, job.simulation);
            for (const PJ::Event &event : events) {
                const int centrality = bins.CentralityBin(event.centrality);
                counter.Read(centrality);
                if (job.simulation ? !PJ::InSampleWindow(event) : !PJ::PassesRunAndTrigger(config, event)) continue;
                const double stored = event.centrality + config.centrality_offset;
                if (!std::isfinite(stored) || stored < 0 || stored >= 80) continue;
                if (!std::isfinite(event.vertex_z) || std::fabs(event.vertex_z) >= config.vertex_cut) continue;
                charge_energy->Fill(event.mbd_charge_sum, event.total_calo_energy);
                label->Fill(stored);
                counter.Selected(centrality, 1.);
            }
        }

        PJ::WriteOutput(job, booked);
    } catch (const std::exception &error) { PJ::Fail(error); }
}
