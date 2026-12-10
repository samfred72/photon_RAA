// Efficiency of the photon trigger for the analysis photons, measured in minimum-bias events (core "trigger", data only).
// A minimum-bias event holds reference bit 12 (MBD N&S >= 2, vtx < 10 cm) or 14 (vtx < 150 cm) in its scaled bits.
// Both lie inside the MBD condition of the photon trigger (Photon 12 GeV + MBD N&S >= 2, vtx < 150 cm), so on such an
// event the photon trigger fires when its calorimeter part does. Every candidate of the event counts in the
// denominator, and in the numerator when the live bits hold the photon trigger, analysis.trigger_used[0]. The event
// selection is that of the spectrum (run, classifier, vertex, MBD-calorimeter band) without its trigger.
// Per run it also writes the GL1 live and scaled counts of the reference bits and the photon trigger over the parts,
// the photon trigger's exposure (h_exposure_run, as the spectrum) and the photon-triggered events and photons, for the
// run quality and for weighting the runs by their exposure.
#include "PhotonJetIO.h"
#include "PhotonJetHistograms.h"
#include <TTreeReader.h>
#include <TTreeReaderArray.h>
#include <TTreeReaderValue.h>

namespace Trig {
const int kNReferences = 2;
const int kReference[kNReferences] = {12, 14};
const int kNLevels = 3;
const char *const kLevels[kNLevels] = {"accepted", "tight", "tight_iso"};
// 1 GeV from 12 GeV, where the Au+Au candidates start, to 36 GeV, so that any binning on whole GeV can be summed.
const std::vector<double> kEt = {12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 27, 28, 29, 30, 31, 32, 33, 34, 35, 36, 40};
}

// The trigger words of every event of a part, in the order of PJ::LoadPart's events, and the GL1 counts of `bits`
// over the part: last minus first event, as the exposure, without the rejected rows of `events`.
struct PartTriggers
{
    std::vector<ULong64_t> live, scaled;
    std::vector<double> live_count, scaled_count;
};
PartTriggers ReadTriggers(TFile &file, const std::vector<int> &bits, const std::vector<PJ::Event> &events)
{
    TTreeReader reader("eventTree", &file);
    TTreeReaderValue<ULong64_t> trig_live(reader, "trig_live"), trig_scaled(reader, "trig_scaled");
    TTreeReaderArray<ULong64_t> gl1_live(reader, "gl1_live"), gl1_scaled(reader, "gl1_scaled");
    PartTriggers part;
    std::vector<ULong64_t> live_low(bits.size(), ~0ULL), live_high(bits.size(), 0);
    std::vector<ULong64_t> scaled_low(bits.size(), ~0ULL), scaled_high(bits.size(), 0);
    bool counted = false;
    while (reader.Next()) {
        const size_t row = part.live.size();
        part.live.push_back(*trig_live);
        part.scaled.push_back(*trig_scaled);
        if (row >= events.size()) throw std::runtime_error(std::string("trigger words and events differ in ") + file.GetName());
        if (events[row].rejected) continue;
        counted = true;
        for (size_t i = 0; i < bits.size(); ++i) {
            const size_t bit = bits[i];
            if (gl1_live.GetSize() <= bit || gl1_scaled.GetSize() <= bit)
                throw std::runtime_error(std::string("GL1 counters without bit ") + std::to_string(bit) + " in " + file.GetName());
            live_low[i] = std::min(live_low[i], gl1_live[bit]);
            live_high[i] = std::max(live_high[i], gl1_live[bit]);
            scaled_low[i] = std::min(scaled_low[i], gl1_scaled[bit]);
            scaled_high[i] = std::max(scaled_high[i], gl1_scaled[bit]);
        }
    }
    if (reader.GetEntryStatus() != TTreeReader::kEntryBeyondEnd)
        throw std::runtime_error(std::string("cannot read the trigger words of ") + file.GetName());
    for (size_t i = 0; i < bits.size(); ++i) {
        part.live_count.push_back(!counted ? 0. : static_cast<double>(live_high[i] - live_low[i]));
        part.scaled_count.push_back(!counted ? 0. : static_cast<double>(scaled_high[i] - scaled_low[i]));
    }
    return part;
}

void TriggerEfficiency(const std::string &config_path, const std::string &product,
                       const std::string &input = "", const std::string &tag = "")
{
    try {
        /////////////////////////////////////
        // Configuration, inputs and histograms
        /////////////////////////////////////
        PJ::Job job(config_path, product, input, tag, "trigger");
        if (job.simulation) throw std::runtime_error("the trigger efficiency is measured in data only");
        const PJ::Config &config = job.config;
        if (config.trigger_used.empty() || config.lumi_mb_bit < 0)
            throw std::runtime_error("the trigger efficiency needs analysis.trigger_used and analysis.lumi_mb_bit");
        const int probe = config.trigger_used.front();
        const std::vector<int> counted = {Trig::kReference[0], Trig::kReference[1], probe};
        const PJ::BinLayout bins(config);
        PJ::HistogramList booked;
        const PJ::EventCounter counter(booked, bins);
        const std::vector<double> runs = PJ::UniformBins(config.run_max - config.run_min + 1, config.run_min - 0.5, config.run_max + 0.5);
        const std::vector<double> &classes = config.centrality_bins, percent = PJ::UniformBins(100, 0, 100);

        // Candidates of the minimum-bias events per run, E_T and centrality: all, and those whose event fired the photon trigger.
        TH3D *candidates[Trig::kNReferences][Trig::kNLevels][2];
        for (int r = 0; r < Trig::kNReferences; ++r)
            for (int l = 0; l < Trig::kNLevels; ++l)
                for (int fired = 0; fired < 2; ++fired)
                    candidates[r][l][fired] = booked.Book3D(
                        Form("h_trig_%s_ref%d_%s", fired ? "fired" : "all", Trig::kReference[r], Trig::kLevels[l]),
                        Form("%s candidates of scaled bit %d events%s;Run;E_{T} [GeV];Centrality [%%]", Trig::kLevels[l],
                             Trig::kReference[r], fired ? Form(", live bit %d", probe) : ""),
                        runs, Trig::kEt, classes);
        // Minimum-bias events with a class and a vertex per run and 1 % of centrality, and those outside the band.
        TH2D *reference_events[Trig::kNReferences], *reference_band_fail[Trig::kNReferences];
        for (int r = 0; r < Trig::kNReferences; ++r) {
            reference_events[r] = booked.Book2D(Form("h_ref%d_events_run", Trig::kReference[r]),
                                                Form("Scaled bit %d events;Run;Centrality [%%]", Trig::kReference[r]), runs, percent);
            reference_band_fail[r] = booked.Book2D(Form("h_ref%d_band_fail_run", Trig::kReference[r]),
                                                   Form("Scaled bit %d events outside the band;Run;Centrality [%%]", Trig::kReference[r]), runs, percent);
        }
        // GL1 live and scaled counts per run, summed over the parts.
        std::vector<TH1D *> live_run, scaled_run;
        for (int bit : counted) {
            live_run.push_back(booked.Book1D(Form("h_gl1_live_run_bit%d", bit), Form("Live count of bit %d;Run;Triggers", bit), runs));
            scaled_run.push_back(booked.Book1D(Form("h_gl1_scaled_run_bit%d", bit), Form("Scaled count of bit %d;Run;Triggers", bit), runs));
        }
        // As the spectrum: the live count of analysis.lumi_mb_bit over each part divided by the run-averaged prescale of the photon trigger.
        TH1D *exposure = booked.Book1D("h_exposure_run", "Photon-trigger exposure;Run;Minimum-bias events", runs);
        // Photon-triggered events with a class and a vertex, those outside the band, and the tight isolated candidates
        // inside analysis.pT_bins of the selected ones (region A of the spectrum).
        TH2D *photon_events = booked.Book2D("h_photon_events_run", Form("Scaled bit %d events;Run;Centrality [%%]", probe), runs, classes);
        TH2D *photon_band_fail = booked.Book2D("h_photon_band_fail_run", Form("Scaled bit %d events outside the band;Run;Centrality [%%]", probe), runs, classes);
        TH2D *photon_tight_iso = booked.Book2D("h_photon_tight_iso_run", Form("Tight isolated candidates of scaled bit %d events;Run;Centrality [%%]", probe), runs, classes);

        for (const PJ::InputPart &part : job.parts) {
            /////////////////////////////////////
            // One part: its events, trigger words and GL1 counts
            /////////////////////////////////////
            std::unique_ptr<TFile> file = PJ::OpenRoot(part.path);
            const std::vector<PJ::Event> events = PJ::LoadPart(*file, config, false);
            const PartTriggers triggers = ReadTriggers(*file, counted, events);
            if (triggers.live.size() != events.size()) throw std::runtime_error("trigger words and events differ in " + part.path);
            if (events.empty() || !PJ::PassesRun(config, events.front())) {
                for (const PJ::Event &event : events) counter.Read(bins.CentralityBin(event.centrality));
                continue;
            }
            const int run = events.front().run;
            for (size_t i = 0; i < counted.size(); ++i) {
                live_run[i]->Fill(run, triggers.live_count[i]);
                scaled_run[i]->Fill(run, triggers.scaled_count[i]);
            }
            if (events.front().lumi_prescale > 0) exposure->Fill(run, PJ::PartExposure(events));

            for (size_t e = 0; e < events.size(); ++e) {
                const PJ::Event &event = events[e];
                const int centrality = bins.CentralityBin(event.centrality);
                counter.Read(centrality);

                /////////////////////////////////////
                // Event selection: the spectrum's without the trigger
                /////////////////////////////////////
                const bool photon_trigger = PJ::PassesRunAndTrigger(config, event);
                bool reference[Trig::kNReferences];
                for (int r = 0; r < Trig::kNReferences; ++r) reference[r] = (triggers.scaled[e] >> Trig::kReference[r]) & 1ULL;
                if (!photon_trigger && !reference[0] && !reference[1]) continue;
                if (centrality < 0 || !PJ::HasVertex(config, event)) continue;
                for (int r = 0; r < Trig::kNReferences; ++r) {
                    if (!reference[r]) continue;
                    reference_events[r]->Fill(run, event.centrality);
                    if (!event.mbd_calo_pass) reference_band_fail[r]->Fill(run, event.centrality);
                }
                if (photon_trigger) {
                    photon_events->Fill(run, event.centrality);
                    if (!event.mbd_calo_pass) photon_band_fail->Fill(run, event.centrality);
                }
                if (!event.mbd_calo_pass) continue;
                if (photon_trigger) counter.Selected(centrality, 1.);
                const bool fired = (triggers.live[e] >> probe) & 1ULL;

                /////////////////////////////////////
                // Candidates
                /////////////////////////////////////
                for (const PJ::Photon &photon : event.photons) {
                    const PJ::Candidate k = PJ::SelectPhoton(photon, config, bins, false, 1.);
                    if (!k.accepted) continue;
                    if (photon_trigger && k.region == PJ::kTightIso && PJ::FindBin(k.et, config.pT_bins) >= 0)
                        photon_tight_iso->Fill(run, event.centrality);
                    const bool at_level[Trig::kNLevels] = {true, k.tight, k.region == PJ::kTightIso};
                    for (int r = 0; r < Trig::kNReferences; ++r) {
                        if (!reference[r]) continue;
                        for (int l = 0; l < Trig::kNLevels; ++l) {
                            if (!at_level[l]) continue;
                            candidates[r][l][0]->Fill(run, k.et, event.centrality);
                            if (fired) candidates[r][l][1]->Fill(run, k.et, event.centrality);
                        }
                    }
                }
            }
        }

        PJ::WriteOutput(job, booked);
    } catch (const std::exception &error) { PJ::Fail(error); }
}
