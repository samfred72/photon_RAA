// Reads one part of the collaborator_v2 or collaborator_v3 PhotonJetTrees into Events. The eventTree holds one row per
// event with every object as an array, and the part's metadata is JSON text in meta/: its generator
// sample, its jet collections, and the order of the isolation cones and shower definitions inside
// the per-photon arrays. The layout is the same for pp and Au+Au. No selection is applied here.
#pragma once
#include "PhotonJetObjects.h"
#include "PhotonJetConfig.h"
#include "MbdCaloCoreCut.h"
#include "PhotonFloorShapes.h"
#include "../../CrossSectionWeights.h"
#include <TFile.h>
#include <TObjString.h>
#include <TTree.h>
#include <TTreeReader.h>
#include <TTreeReaderArray.h>
#include <TTreeReaderValue.h>
#include <cmath>
#include <cstring>
#include <memory>

namespace PJ {
namespace ReaderDetail {
inline YAML::Node Meta(TFile &file, const std::string &name)
{
    TObjString *text = dynamic_cast<TObjString *>(file.Get(("meta/" + name).c_str()));
    if (!text) throw std::runtime_error("missing meta/" + name + " in " + file.GetName());
    return YAML::Load(text->GetString().Data());
}
// The metadata stores a double as its bit pattern, {"f64": bits}.
inline double F64(const YAML::Node &node)
{
    const ULong64_t bits = node["f64"].as<ULong64_t>();
    double value;
    std::memcpy(&value, &bits, sizeof value);
    return value;
}
// The constants with the per-photon array layout (the order of the isolation cones and shower views). A part
// glued from several chunks carries its first chunk's constants, which lack the layout when that chunk holds no
// photon, so it then comes from the first chunk that has it: meta/consolidation keeps every chunk's own.
inline YAML::Node LayoutConstants(TFile &file)
{
    const YAML::Node top = Meta(file, "constants");
    if (top["isolationWitnesses.radius"]) return top;
    for (const YAML::Node &chunk : Meta(file, "consolidation")["chunks"])
        if (chunk["original_meta"]["constants"]["isolationWitnesses.radius"]) return chunk["original_meta"]["constants"];
    return top;   // a part without photons
}
// Position of the first element of `list` that `match` accepts.
template<class Match> size_t Position(const YAML::Node &list, Match match, const std::string &what)
{
    for (size_t i = 0; i < list.size(); ++i)
        if (match(list[i])) return i;
    throw std::runtime_error("no " + what + " in the part metadata");
}
// The generator sample of the part, from meta/source: run28_photonjet10 -> photon10,
// run28_jet12_double -> jet12_double, as CrossSectionWeights.h knows them.
inline PPG12::SampleConfig SampleOf(std::string name)
{
    if (name.rfind("run28_", 0) == 0) name = name.substr(6);
    if (name.rfind("photonjet", 0) == 0) name = "photon" + name.substr(9);
    return PPG12::GetSampleConfig(name);
}
// Tag every event with the weight and truth-pT window of the part's sample: from photonjet.sample_table when
// the config has one (the Au+Au embedded samples), else from CrossSectionWeights.h.
inline void AssignSample(const YAML::Node &source, const Config &config, std::vector<Event> &events)
{
    const std::string name = source["sample"].as<std::string>();
    if (!config.sample_table.empty()) {
        const auto entry = std::find_if(config.sample_table.begin(), config.sample_table.end(), [&](const Config::Sample &s) { return s.name == name; });
        if (entry == config.sample_table.end()) throw std::runtime_error("generator sample " + name + " is not in photonjet.sample_table");
        for (Event &event : events) {
            event.sample_weight = entry->weight;
            event.window_low = entry->low;
            event.window_high = entry->high;
            event.stitch_window = entry->owner == "stitch_photon";
            event.jet_sample = entry->owner == "leading_jet_r04";
        }
        return;
    }
    const PPG12::SampleConfig sample = SampleOf(name);
    if (!sample.valid) throw std::runtime_error("unknown generator sample " + name);
    for (Event &event : events) {
        event.sample_weight = sample.weight;
        event.jet_sample = sample.isbackground;
        event.window_low = sample.isbackground ? sample.jet_pt_lower : sample.photon_pt_lower;
        event.window_high = sample.isbackground ? sample.jet_pt_upper : sample.photon_pt_upper;
        event.cluster_et_upper = sample.isbackground ? sample.cluster_ET_upper : 1e9;
        event.double_interaction = source["si_di_role"].as<std::string>() == "DI";
    }
}
inline bool HasBranch(TFile &file, const char *name)
{
    TTree *tree = dynamic_cast<TTree *>(file.Get("eventTree"));
    return tree && tree->GetBranch(name);
}
// The band family of a part, chosen as the producer does (FillPhotonQA.C fileFamily): embedded inclusive-jet simulation
// "jetsim", other simulation "phosim", data "data".
inline std::string BandFamily(TFile &file, bool simulation)
{
    if (!simulation) return "data";
    const std::string dataset = Meta(file, "source")["dataset"].as<std::string>();
    return dataset == "isSimInclusive" || dataset == "isSimEmbeddedInclusive" ? "jetsim" : "phosim";
}
// The MBD-calorimeter band of one family (data, phosim, jetsim): from photonjet.mbd_calo_band_file, written by
// DeriveMbdCaloBand.C, or else the producer's frozen mbd_calo_cubic_20261020. A band file serves a vertex window up to
// the one of its inputs (its vertex_cut, 10 cm when the file has none).
inline mbdcalo::Band BandOf(const Config &config, const std::string &family)
{
    if (config.mbd_calo_band_file.empty()) return mbdcalo::loadCalibration(family);
    const YAML::Node bands = YAML::LoadFile(config.mbd_calo_band_file);
    if (config.vertex_cut > Get(bands, "vertex_cut", 10.))
        throw std::runtime_error("analysis.vertex_cut is wider than the window " + config.mbd_calo_band_file + " was derived at");
    const YAML::Node band = bands[family];
    if (!band) throw std::runtime_error("no " + family + " band in " + config.mbd_calo_band_file);
    const double domain_high = band["domain_high"].as<double>();
    auto function = [&](const std::string &key) {
        const std::vector<double> coefficients = band[key].as<std::vector<double>>();
        if (coefficients.size() != 4) throw std::runtime_error("the " + family + " band " + key + " is not a cubic in " + config.mbd_calo_band_file);
        auto f = std::make_shared<TF1>(("mbdcalo_file_" + family + "_" + key).c_str(), "pol3", 0., domain_high / 1000.);
        f->SetParameters(coefficients.data());
        return f;
    };
    return mbdcalo::Band{function("mean"), function("sigma"), band["fit_low"].as<double>(), band["fit_high"].as<double>(), domain_high};
}
// The pT, eta and phi arrays of one jet collection.
struct JetArrays {
    TTreeReaderArray<Double_t> pt, eta, phi;
    double radius;
    JetArrays(TTreeReader &reader, const std::string &name, double r)
        : pt(reader, (name + "_pt").c_str()), eta(reader, (name + "_eta").c_str()), phi(reader, (name + "_phi").c_str()), radius(r) {}
};
} // namespace ReaderDetail

inline std::vector<Event> LoadPart(TFile &file, const Config &config, bool simulation)
{
    using namespace ReaderDetail;

    /////////////////////////////////////
    // Where things are inside the arrays
    /////////////////////////////////////
    const YAML::Node constants = LayoutConstants(file), collections = Meta(file, "collections");
    // Per photon, the isolation witnesses come in the order of their cone radii and the shower views in
    // the order of their definitions. The analysis takes the cone of analysis.reco_cone_size and the shower
    // definition the photon-ID model was trained on (H70 in pp, H0 in Au+Au).
    // A part without any photon carries none of these, and its photon arrays stay empty.
    const YAML::Node radii = constants["isolationWitnesses.radius"], views = constants["showerViews.definition_name"];
    size_t n_radii = 0, n_views = 0, iso_at = 0, view_at = 0, h70_at = 0;   // h70_at: the grid centre of the cells
    if (radii) {
        const double cone = 0.1 * config.reco_cone_size;
        const std::string model_view = constants["models.shower_definition_id"].as<std::string>();
        n_radii = radii.size();
        n_views = views.size();
        iso_at = Position(radii, [&](const YAML::Node &r) { return std::fabs(F64(r) - cone) < 1e-6; }, "isolation cone " + std::to_string(cone));
        view_at = Position(views, [&](const YAML::Node &v) { return v.as<std::string>() == model_view; }, "shower view " + model_view);
        if (config.floor_score_gev > 0)
            h70_at = Position(views, [&](const YAML::Node &v) { return v.as<std::string>() == "H70"; }, "shower view H70");
    }
    // The reconstructed jets of photonjet.jet_input in the analysis radius.
    const YAML::Node reco = collections["reco"];
    const std::string jet = reco[Position(reco, [&](const YAML::Node &c) {
        return c["input_identity"].as<std::string>() == config.jet_input && std::fabs(F64(c["radius"]) - config.jet_radius) < 1e-6;
    }, "jet collection " + config.jet_input + " with R = " + std::to_string(config.jet_radius))]["name"].as<std::string>();

    /////////////////////////////////////
    // Branches
    /////////////////////////////////////
    TTreeReader reader("eventTree", &file);
    TTreeReaderValue<Int_t> run(reader, "evt_run");
    TTreeReaderValue<ULong64_t> trig_scaled(reader, "trig_scaled");
    TTreeReaderValue<Double_t> vtx_z(reader, "vtx_z"), cent_value(reader, "cent_value"), calo_total(reader, "calo_total"), calo_emcal(reader, "calo_emcal");
    TTreeReaderValue<Double_t> truth_vtx_z(reader, "truth_vtx_z"), truth_mbvtx_z(reader, "truth_mbvtx_z");
    // photonjet.require_minimum_bias: the minimum-bias classifier's decision, 1 = pass.
    std::unique_ptr<TTreeReaderValue<Int_t>> mb_decision;
    if (config.require_minimum_bias) mb_decision = std::make_unique<TTreeReaderValue<Int_t>>(reader, "cent_mb_decision");
    // photonjet.mbd_calo_core_cut: the band of the part's family.
    std::unique_ptr<mbdcalo::Band> mbd_calo;
    std::unique_ptr<TTreeReaderValue<Double_t>> mbd_charge;
    if (config.mbd_calo_core_cut || HasBranch(file, "mbd_charge_sum")) mbd_charge = std::make_unique<TTreeReaderValue<Double_t>>(reader, "mbd_charge_sum");
    if (config.mbd_calo_core_cut) mbd_calo = std::make_unique<mbdcalo::Band>(BandOf(config, BandFamily(file, simulation)));
    // collaborator_v3 Au+Au data: the rows of events the minimum-bias classifier rejected before reconstruction.
    std::unique_ptr<TTreeReaderValue<Int_t>> reject_reason;
    if (HasBranch(file, "evt_reject_reason")) reject_reason = std::make_unique<TTreeReaderValue<Int_t>>(reader, "evt_reject_reason");
    TTreeReaderArray<Double_t> pho_et(reader, "pho_et"), pho_eta(reader, "pho_eta"), pho_phi(reader, "pho_phi");
    TTreeReaderArray<Double_t> pho_bdt_score(reader, config.score_branch.c_str()), pho_time_ns(reader, "pho_time_ns");
    TTreeReaderArray<Int_t> pho_id_class(reader, "pho_id_class"), pho_iso_class(reader, "pho_iso_class");
    TTreeReaderArray<Int_t> pho_assoc_truthpho(reader, "pho_assoc_truthpho"), pho_assoc_state(reader, "pho_assoc_state");
    // photonjet.truth_match plink: the reco-truth photon links of the simulation, the final ones of link class 0.
    const bool plink = simulation && config.truth_match == "plink";
    std::unique_ptr<TTreeReaderArray<Int_t>> plink_reco, plink_truth, plink_class;
    std::unique_ptr<TTreeReaderArray<Double_t>> plink_metric;
    if (plink) {
        plink_reco = std::make_unique<TTreeReaderArray<Int_t>>(reader, "plink_reco");
        plink_truth = std::make_unique<TTreeReaderArray<Int_t>>(reader, "plink_truth");
        plink_class = std::make_unique<TTreeReaderArray<Int_t>>(reader, "plink_class");
        plink_metric = std::make_unique<TTreeReaderArray<Double_t>>(reader, "plink_metric");
    }
    TTreeReaderArray<Int_t> pho_ppg12_mask(reader, "pho_ppg12_tower_mask_state");
    // The producer's NPB score of every photon, PPG12's model. The pho_npbcap_* capture list holds the same score
    // but is not aligned with the photons in Au+Au data (a different length in 15 % of the events with photons).
    TTreeReaderArray<Double_t> pho_npb_score(reader, "pho_npb_score");
    // The producer's active preselection of every photon: in Au+Au e11/e33 < 0.98, 0.6 < et1 < 1, 0.8 < e32/e35 < 1
    // and weta < 0.6 (photonjet.require_preselection).
    TTreeReaderArray<Int_t> pho_presel_active(reader, "pho_presel_active");
    TTreeReaderArray<Double_t> isow_cone_sum(reader, "isow_cone_sum");
    TTreeReaderArray<Double_t> shv_weta(reader, "shv_weta_cogx"), shv_wphi(reader, "shv_wphi_cogx"), shv_e11e33(reader, "shv_e11_over_e33"), shv_e32e35(reader, "shv_e32_over_e35");
    TTreeReaderArray<Double_t> shv_et1(reader, "shv_et1"), shv_et2(reader, "shv_et2"), shv_et3(reader, "shv_et3"), shv_et4(reader, "shv_et4");
    TTreeReaderArray<Int_t> shv_center_eta_index(reader, "shv_center_eta_index"), shv_center_phi_index(reader, "shv_center_phi_index");
    // photonjet.floor_score_gev: the cells of every photon, cell_pho naming the photon, for the recomputed photon-ID score.
    const bool floor_score = config.floor_score_gev > 0;
    std::unique_ptr<TTreeReaderArray<Int_t>> cell_pho, cell_ieta, cell_iphi, cell_owned, cell_good;
    std::unique_ptr<TTreeReaderArray<Double_t>> cell_e, cell_raw;
    if (floor_score) {
        cell_pho = std::make_unique<TTreeReaderArray<Int_t>>(reader, "cell_pho");
        cell_ieta = std::make_unique<TTreeReaderArray<Int_t>>(reader, "cell_ieta");
        cell_iphi = std::make_unique<TTreeReaderArray<Int_t>>(reader, "cell_iphi");
        cell_owned = std::make_unique<TTreeReaderArray<Int_t>>(reader, "cell_rawcluster_owned");
        cell_good = std::make_unique<TTreeReaderArray<Int_t>>(reader, "cell_is_good");
        cell_e = std::make_unique<TTreeReaderArray<Double_t>>(reader, "cell_e");
        cell_raw = std::make_unique<TTreeReaderArray<Double_t>>(reader, "cell_rawcluster_value");
    }
    TTreeReaderArray<Double_t> truthpho_pt(reader, "truthpho_pt"), truthpho_eta(reader, "truthpho_eta"), truthpho_phi(reader, "truthpho_phi");
    TTreeReaderArray<Double_t> truthpho_iso(reader, config.cone_size == 3 ? "truthpho_truth_isolation_r03" : "truthpho_truth_isolation_r04");
    TTreeReaderArray<Int_t> truthpho_prompt_class(reader, "truthpho_prompt_class");
    TTreeReaderArray<Double_t> stitch_photon_pt(reader, "embdiag_stitch_photon_pt");   // filled in embedded simulation only
    TTreeReaderArray<ULong64_t> gl1_live(reader, "gl1_live");
    // Data with analysis.lumi_mb_bit: the run-averaged prescale of the photon trigger, for the luminosity.
    const double lumi_prescale = (config.lumi_mb_bit >= 0 && !simulation) ? F64(Meta(file, "trigger_run_info")["prescale"][config.trigger_used.at(0)]) : 0;
    // photonjet.trigger_name: only the bit that this part's trigger table names so, with an initial prescale >= 0, counts.
    ULong64_t trigger_mask = ~0ULL;
    if (!simulation && !config.trigger_name.empty()) {
        TDirectory *meta = file.GetDirectory("meta");
        const YAML::Node table = Meta(file, meta && meta->GetKey("trigger_selection") ? "trigger_selection" : "trigger_run_info");
        int bit = -1;
        for (size_t i = 0; i < table["name"].size(); ++i)
            if (table["name"][i].as<std::string>() == config.trigger_name) {
                if (bit >= 0) throw std::runtime_error("two bits named " + config.trigger_name + " in " + file.GetName());
                bit = static_cast<int>(i);
            }
        if (bit >= 0 && std::find(config.trigger_used.begin(), config.trigger_used.end(), bit) == config.trigger_used.end())
            throw std::runtime_error(config.trigger_name + " is bit " + std::to_string(bit) + ", outside trigger_used, in " + file.GetName());
        trigger_mask = (bit >= 0 && table["initial_prescale"][bit].as<int>() >= 0) ? 1ULL << bit : 0;
    }
    JetArrays jets(reader, jet, config.jet_radius);
    TTreeReaderArray<Int_t> jet_jes_valid(reader, (jet + "_jes_valid").c_str());
    // Truth jets of the analysis radius, and of R = 0.4 for the sample windows of the jet samples.
    const YAML::Node truth = collections["truth"];
    std::vector<std::unique_ptr<JetArrays>> truth_jets;
    for (double radius : {config.jet_radius, 0.4}) {
        if (!truth_jets.empty() && std::fabs(radius - truth_jets.front()->radius) < 1e-6) continue;
        const size_t at = Position(truth, [&](const YAML::Node &c) { return std::fabs(F64(c["radius"]) - radius) < 1e-6; }, "truth jets with R = " + std::to_string(radius));
        truth_jets.push_back(std::make_unique<JetArrays>(reader, truth[at]["name"].as<std::string>(), radius));
    }

    /////////////////////////////////////
    // One Event per row
    /////////////////////////////////////
    std::vector<Event> events;
    while (reader.Next()) {
        Event event;
        event.run = *run;
        event.scaled_trigger_bits = *trig_scaled & trigger_mask;
        event.vertex_z = *vtx_z;
        // cent_value k is the (k-1)-k % slice (CentralityReco stores division i as i+1): take the slice centre, so the
        // [lo, hi) classes hold the labels lo+1 .. hi, or with photonjet.centrality_offset 0 the label, as the producer.
        // An event that fails the minimum-bias classifier has no centrality with photonjet.require_minimum_bias, as in
        // data. One outside the band of photonjet.mbd_calo_core_cut keeps its centrality and is not selected.
        const bool no_class = mb_decision && **mb_decision != 1;
        event.centrality = no_class ? std::numeric_limits<double>::quiet_NaN() : *cent_value - config.centrality_offset;
        event.rejected = reject_reason && **reject_reason == 1;
        if (mbd_charge) event.mbd_charge_sum = **mbd_charge;
        event.mbd_calo_pass = !mbd_calo || mbd_calo->pass(**mbd_charge, *calo_total);
        event.total_calo_energy = *calo_total;
        event.emcal_total_energy = *calo_emcal;
        event.truth_vertex_z = *truth_vtx_z;
        event.truth_mb_vertex_z = *truth_mbvtx_z;
        if (simulation && stitch_photon_pt.GetSize()) event.stitch_photon_pt = stitch_photon_pt[0];
        if (config.lumi_mb_bit >= 0 && !simulation) { event.lumi_live = gl1_live[config.lumi_mb_bit]; event.lumi_prescale = lumi_prescale; }

        const size_t n = pho_et.GetSize();
        if (isow_cone_sum.GetSize() != n * n_radii || shv_et1.GetSize() != n * n_views)
            throw std::runtime_error(std::string("isolation or shower-view arrays of unexpected length in ") + file.GetName());
        std::vector<std::vector<ShowerCell>> cells(floor_score ? n : 0);
        for (size_t i = 0; floor_score && i < cell_pho->GetSize(); ++i) {
            const int j = (*cell_pho)[i];
            if (j < 0 || static_cast<size_t>(j) >= n) throw std::runtime_error(std::string("cell of no photon in ") + file.GetName());
            cells[j].push_back({(*cell_ieta)[i], (*cell_iphi)[i], (*cell_e)[i], (*cell_raw)[i], (*cell_owned)[i] == 1, (*cell_good)[i] == 1});
        }
        for (size_t j = 0; j < n; ++j) {
            const size_t w = n_radii * j + iso_at, v = n_views * j + view_at;
            Photon p;
            p.photon_et = pho_et[j]; p.photon_eta = pho_eta[j]; p.photon_phi = pho_phi[j];
            p.bdt_score = pho_bdt_score[j]; p.cent_value = *cent_value; p.id_class = pho_id_class[j];
            // The recomputed score replaces only a finite stored one: a photon the producer leaves unscored (outside the
            // model's domain or with invalid inputs) stays unscored, so the candidates are those of the stored score.
            if (floor_score && std::isfinite(p.bdt_score))
                p.bdt_score = FloorScore(config.floor_score_model, config.system == "auau",
                                         ShapesAtFloor(cells[j], config.floor_score_gev, shv_center_eta_index[n_views * j + h70_at],
                                                       shv_center_phi_index[n_views * j + h70_at]),
                                         pho_et[j], pho_eta[j], *vtx_z, *cent_value);
            p.iso = isow_cone_sum[w]; p.iso_class = pho_iso_class[j];
            p.weta = shv_weta[v]; p.wphi = shv_wphi[v]; p.e11e33 = shv_e11e33[v]; p.e32e35 = shv_e32e35[v];
            p.et1 = shv_et1[v]; p.et2 = shv_et2[v]; p.et3 = shv_et3[v]; p.et4 = shv_et4[v];
            p.shower_center_eta_index = shv_center_eta_index[v]; p.shower_center_phi_index = shv_center_phi_index[v];
            p.ppg12_masked = pho_ppg12_mask[j] > 0;
            p.npb_score = pho_npb_score[j]; p.time = pho_time_ns[j]; p.presel_active = pho_presel_active[j];
            // State 2: the cluster's dominant primary is a truth photon, the one at this index. Unlike a
            // distance match this survives a wrong vertex, as in double-interaction events.
            if (simulation && !plink && pho_assoc_state[j] == 2) p.truth_index = pho_assoc_truthpho[j];
            event.photons.push_back(p);
        }
        // photonjet.truth_match plink: the truth photon of each final link, as the producer's eventMatches.
        for (size_t l = 0; plink && l < plink_reco->GetSize(); ++l) {
            const int reco_at = (*plink_reco)[l], truth_at = (*plink_truth)[l];
            if ((*plink_class)[l] != 0 || reco_at < 0 || truth_at < 0) continue;
            if (static_cast<size_t>(reco_at) >= n || static_cast<size_t>(truth_at) >= truthpho_pt.GetSize())
                throw std::runtime_error(std::string("photon link outside its collections in ") + file.GetName());
            Photon &p = event.photons[reco_at];
            if (p.truth_index >= 0) throw std::runtime_error(std::string("reco photon with two final links in ") + file.GetName());
            p.truth_index = truth_at;
            p.truth_metric = (*plink_metric)[l];
        }
        // Jets without a valid energy-scale correction are left out.
        for (size_t i = 0; i < jets.pt.GetSize(); ++i)
            if (jet_jes_valid[i]) event.jets.push_back({jets.pt[i], jets.eta[i], jets.phi[i], jets.radius});
        if (simulation) {
            for (size_t i = 0; i < truthpho_pt.GetSize(); ++i)
                event.truths.push_back({truthpho_pt[i], truthpho_eta[i], truthpho_phi[i], truthpho_iso[i], truthpho_prompt_class[i]});
            for (const auto &truth : truth_jets)
                for (size_t i = 0; i < truth->pt.GetSize(); ++i) event.truth_jets.push_back({truth->pt[i], truth->eta[i], truth->phi[i], truth->radius});
        }
        events.push_back(std::move(event));
    }
    // A missing branch or one of another type stops the reader at once.
    if (reader.GetEntryStatus() != TTreeReader::kEntryBeyondEnd)
        throw std::runtime_error(std::string("cannot read the eventTree of ") + file.GetName() + " (missing or wrong-type branch?)");
    if (simulation && config.sample_weights) AssignSample(Meta(file, "source"), config, events);
    return events;
}
} // namespace PJ
