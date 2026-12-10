// Photonjet configuration: existing YAML keys, checked once before processing.
#pragma once
#include <yaml-cpp/yaml.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

namespace PJ
{
enum class Product { Data, Signal, Inclusive };
inline Product ParseProduct(const std::string &name)
{
    if (name == "data") return Product::Data;
    if (name == "sim_signal") return Product::Signal;
    if (name == "sim_inclusive") return Product::Inclusive;
    throw std::runtime_error("unknown product '" + name + "' (expected data, sim_signal, sim_inclusive)");
}
inline const char *ProductName(Product p)
{
    return p == Product::Data ? "data" : p == Product::Signal ? "sim_signal" : "sim_inclusive";
}
inline const char *InputListKey(Product p)
{
    return p == Product::Data ? "data_files_list" : p == Product::Signal ? "sim_signal_files_list" : "sim_inclusive_files_list";
}

struct Config
{
    // photonjet block
    std::string system = "pp";           // pp | auau
    std::string threshold_source = "formula"; // formula | tree
    // Tree mode: tight = stored photon-ID score >= tight_score_min and non-tight = score in nontight_score_window
    // [lo, hi) instead of the producer's ID classes 3 and 1 (unset: the classes).
    double tight_score_min = -1;
    std::vector<double> nontight_score_window;
    // Tree mode in Au+Au, the PPG19 note's working points as lines in the event's cent_value c, on the photon-ID score of
    // score_branch: tight s > a + b c and non-tight low < s < a + b c (tight_score_line [a, b], nontight_score_line
    // [low, a, b]), isolated cone < a + b c and non-isolated cone > a + b c + gap (isolation_line [a, b, gap]), as the
    // producer's TreeToHists profile. Unset: the classes pho_id_class and pho_iso_class.
    std::string score_branch = "pho_bdt_score";
    std::vector<double> tight_score_line, nontight_score_line, isolation_line;
    // photonjet.floor_score_gev > 0: the photon-ID score is recomputed in place of score_branch, by the TMVA RBDT model
    // floor_score_model, on shower shapes from the stored cells with only the towers above this floor (PhotonFloorShapes.h).
    // The working points stay those of the system: in pp the formula lines of analysis.tight and non_tight, in Au+Au
    // tight_score_line and nontight_score_line. The preselection windows keep the stored shower view, and a photon without
    // a finite stored score stays unscored.
    double floor_score_gev = 0;
    std::string floor_score_model;
    // The ABCD of the PPG19 note: photons also need the producer's active preselection (pho_presel_active == 1),
    // and each region keeps only the highest-ET photon of the event (the producer's regionLeaders).
    int require_preselection = 0;
    int region_leaders = 0;
    // Au+Au: an event that fails the minimum-bias classifier (the trees' cent_mb_decision) has no centrality, as in the
    // data, where its cent_value is NaN. The embedded simulation keeps a centrality for such events, which have no Au+Au
    // underlying event (6 % of them, user 2026-10-20).
    int require_minimum_bias = 0;
    // Au+Au: the producer's MBD-calorimeter core band (MbdCaloCoreCut.h, mbd_calo_cubic_20261020). An event whose total
    // calorimeter energy (calo_total) lies outside mean +- 3.5 core sigma at its MBD charge sum (mbd_charge_sum), or
    // whose charge is outside [0, 2120), is not selected. In simulation its truth photons stay in the efficiency's
    // denominator. Data, the embedded photon samples and the embedded inclusive-jet samples each take their own band.
    // Derived after the minimum-bias classifier at |z| < 10 cm (user 2026-10-20).
    int mbd_calo_core_cut = 0;
    // The band coefficients per family from this file (DeriveMbdCaloBand.C) instead of the frozen mbd_calo_cubic_20261020.
    std::string mbd_calo_band_file;
    // Au+Au: the event's centrality is cent_value - centrality_offset. 0.5 puts the label k at the centre of its slice
    // (k-1)-k %, so a class [lo, hi) holds the labels lo+1 .. hi. 0 takes the label itself, as the producer's TreeToHists:
    // a class [lo, hi) then holds the labels lo .. hi-1, and the 5 % slice of the centrality weights is floor(cent_value / 5).
    double centrality_offset = 0.5;
    // Simulation: the truth photon of a reconstructed photon. assoc: the dominant primary of the cluster (pho_assoc_state 2).
    // plink: its final reco-truth link (plink_class 0), the producer's match. With plink and region_leaders a truth photon
    // is signal in one region only, that of its leader with the smallest link metric, then the highest ET, then the
    // region (A, B, C, D) and the photon order, as the producer's leakage witnesses.
    std::string truth_match = "assoc";
    int apply_shower_shape_windows = 1;
    int require_prompt_class_2 = 1;      // count_fragmentation_as_signal: class 2 is signal like class 1, as in PPG12
    std::string jet_input;               // jets.jet_input_identity to keep: towerinfo_calib (pp), towerinfo_sub1 (Au+Au)
    int sample_weights = 1;              // simulation: PPG12 sample weights and truth-pT windows from CrossSectionWeights.h
    struct Period { std::string name; double lumi_fraction = 1, single_fraction = 1; std::string reweight_file; };
    std::vector<Period> periods;         // simulation: the run periods of the PPG12 blend, see Job::Weight
    // Simulation samples outside CrossSectionWeights.h (the Au+Au embedded ones): the weight of an event the sample
    // owns, and its ownership window on the generator-filter photon (stitch_photon), the leading prompt truth
    // photon (leading_photon) or the leading R = 0.4 truth jet (leading_jet_r04).
    struct Sample { std::string name, owner; double weight = 1, low = -1e9, high = 1e9; };
    std::vector<Sample> sample_table;
    // Au+Au simulation: the weight of each 5 % centrality slice of 0-80 %, p_DATA / p_SIM of the photon (signal) and
    // jet (inclusive) samples, as in the PPG19 note. Empty: no centrality weight.
    std::vector<double> centrality_weights_signal, centrality_weights_inclusive;
    // The PPG19 note's photon preselection windows on the model's shower view, open intervals [lo, hi] (empty: no cut).
    std::vector<double> preselection_et1, preselection_e11e33, preselection_e32e35;
    // Au+Au simulation: a weight by the truth vertex z, weights[i] in [edges[i], edges[i+1]), 1 outside (empty: none).
    std::vector<double> truth_vertex_weight_edges, truth_vertex_weights;
    // Au+Au simulation, in place of truth_vertex_weights: [file, histogram], the weight as the producer applies it,
    // TH1::Interpolate of that histogram at the truth vertex and 0 outside its axis (empty: none).
    std::vector<std::string> truth_vertex_weight_histogram;

    // event level
    double vertex_cut = 30.0;
    int run_min = -1, run_max = -1;
    std::string run_list_file;
    std::set<int> runs;
    // Jets, with the pj_auau reference keys: jet_cone_size 3 is R = 0.3.
    double jet_radius = 0.3, jet_eta_max = 0.8;
    double b2bjet_pT_min = 8.0, b2bjet_dphi = 2.749;   // back-to-back jets of x_Jgamma
    std::vector<double> xjgamma_bins, xjgamma_bins_truth;
    int npb_cut_on = 1;                  // EvtCharacter clusters; default 1 (pp), 0 (Au+Au, where the tree has no score)
    double npb_score_cut = 0.5;
    unsigned int random_seed = 42;
    std::vector<int> trigger_used;       // data: any one of these bits of scaled_trigger_bits
    // photonjet.trigger_name, data: the trigger as the producer's TreeToHists finds it, the bit that the part's trigger table
    // (meta/trigger_selection, else meta/trigger_run_info) names so, with an initial prescale >= 0. A part whose table has no
    // such bit has no triggered event. The bit must be in trigger_used (empty: trigger_used alone).
    std::string trigger_name;
    int lumi_mb_bit = -1;                // data: the minimum-bias bit whose live count, over the prescale of trigger_used[0], is the exposure
    int apply_trigger_eff_correction = 0;
    double trigger_eff_p0 = 1.0, trigger_eff_mu = -2.04, trigger_eff_beta = 3.33;

    // kinematics
    double reco_min_ET = 5.0, reco_max_ET = 1e9;   // photon candidates: reco_min_ET <= ET < reco_max_ET
    std::vector<double> eta_bins, pT_bins, pT_bins_truth;
    std::vector<double> centrality_bins; // Au+Au centrality classes [lo, hi); read but unused in pp
    // Drop, in data and simulation, the clusters that the producer flags under PPG12's tower mask
    // (pho_ppg12_tower_mask_state: mask_phisymm_tight of tower_masks_bdt_nom.root at PPG12's cluster centre).
    int tower_mask_on = 0;
    // photonjet.tower_mask_list: also drop, in data and simulation, the clusters whose centre tower (shv_center_eta_index,
    // shv_center_phi_index of the shower view) is listed there, one "ieta iphi" per row, as MakeTowerMask.C writes it.
    std::string tower_mask_list;
    std::set<std::pair<int, int>> tower_mask;

    // isolation
    int cone_size = 4;                   // 3 -> R = 0.3, 4 -> R = 0.4: the truth isolation, and the reconstructed one by default
    // The reconstructed isolation cone, cone_size unless set. The stored pp cones are topo-cluster cones,
    // PPG12's use_topo_iso definition (2 is R = 0.4), the Au+Au ones underlying-event subtracted tower cones.
    int reco_cone_size = 4;
    double reco_iso_min = -20, reco_iso_max_b = 0.49, reco_iso_max_s = 0.037;
    double reco_noniso_min_shift = 0.8, reco_noniso_max = 20;
    double mc_iso_scale = 1.0, mc_iso_shift = 0.0;
    double truth_iso_max = 4.0;

    // Selection uses scale/NL only; extra resolution is applied to the response, or with eres_all_clusters
    // (PPG12's cluster_eres_all_clusters, its eres systematic variant) to every simulated photon.
    double cluster_escale = 1.0, cluster_escale_nl_slope = 0.0, cluster_escale_nl_ref_ET = 10.0;
    double eres_data_p0 = 0, eres_data_p1 = 0, eres_data_p2 = 0, eres_mc_p0 = 0, eres_mc_p1 = 0, eres_mc_p2 = 0;
    int eres_all_clusters = 0;
    // With eres_all_clusters: 1 smears as the coresoftware ClusterSmearingTool, the width (the data terms, the simulation
    // terms 0) at the cluster energy E = ET cosh(eta), before the scale and the non-linearity, factor max(0, 1 + sigma z).
    int eres_energy = 0;

    // common
    double common_e11_over_e33_min = 0, common_e11_over_e33_max = 0.98, common_wr_cogx_bound = 0, common_weta_cogx_bound = 2.0;
    int common_npb_cut_on = 0;           // npb_score > common_npb_score_cut, as PPG12 and the reference
    double common_npb_score_cut = 0.5;

    // tight
    double t_weta_min = 0, t_weta_max_b = 1.0, t_weta_max_s = 0;
    double t_wphi_min = 0, t_wphi_max_b = 1.0, t_wphi_max_s = 0;
    double t_et1_min_b = 0.5, t_et1_min_s = 0, t_et1_max = 1;
    double t_et2_min = 0, t_et2_max = 1, t_et3_min = 0, t_et3_max = 1, t_et4_min = 0, t_et4_max = 1;
    double t_e11e33_min = 0, t_e11e33_max = 1, t_e32e35_min = 0.8, t_e32e35_max = 1;
    double t_bdt_max = 1.0, t_bdt_min_intercept = 0.0, t_bdt_min_slope = 0.0, t_bdt_min_quad = 0.0;   // quad: E_T^2 term

    // non-tight
    double nt_weta_min = 0, nt_weta_max = 1.0, nt_wphi_min = 0, nt_wphi_max = 1.0;
    double nt_et1_min = 0.6, nt_et1_max = 1, nt_et4_min = 0, nt_et4_max = 1;
    double nt_e11e33_min = 0, nt_e11e33_max = 1, nt_e32e35_min = 0.8, nt_e32e35_max = 1;
    double nt_bdt_min_intercept = 0.0, nt_bdt_min_slope = 0.0, nt_bdt_min_quad = 0.0;
    double nt_bdt_max_intercept = 1.0, nt_bdt_max_slope = 0.0, nt_bdt_max_quad = 0.0;
    int n_nt_fail = 1;
    int weta_on = 1, wphi_on = 1, et1_on = 1, et2_on = 1, et3_on = 1, e11_to_e33_on = 1, e32_to_e35_on = 1, et4_on = 1, bdt_on = 1;
    int weta_fail = 0, wphi_fail = 0, et1_fail = 0, e11_to_e33_fail = 0, e32_to_e35_fail = 0, bdt_fail = 0;

    // response prior reweight
    int unfold_reweight = 0;
    std::string trw_formula = "1";
    std::vector<double> trw_params;
    double trw_xmin = 0, trw_xmax = 100, trw_clamp_min = 0, trw_clamp_max = 1e9;
};

// Keys read so far. The analysis block is shared with the PPG12 and pj_auau configs, and the keys
// of theirs that this code does not read are listed once at start-up instead of failing.
inline std::set<std::string> &ReadKeys()
{
    static std::set<std::string> keys;
    return keys;
}
// Read one key. An absent key returns the default, which LoadConfig takes from the Config struct
// so that every default is written once. A malformed supplied value is an error.
template <class T>
inline T Get(const YAML::Node &n, const char *key, T def)
{
    ReadKeys().insert(key);
    if (!n || !n[key]) return def;
    try
    {
        T value = n[key].as<T>();
        if constexpr (std::is_floating_point<T>::value)
            if (!std::isfinite(value)) throw std::runtime_error("must be finite");
        return value;
    }
    catch (const std::exception &e)
    {
        throw std::runtime_error(std::string("invalid config key '") + key + "': " + e.what());
    }
}
template <class T>
inline std::vector<T> GetList(const YAML::Node &n, const char *key)
{
    ReadKeys().insert(key);
    std::vector<T> v;
    if (!n || !n[key]) return v;
    if (!n[key].IsSequence()) throw std::runtime_error(std::string(key) + " must be a sequence");
    for (const auto &x : n[key])
    {
        T value = x.as<T>();
        if constexpr (std::is_floating_point<T>::value)
            if (!std::isfinite(value)) throw std::runtime_error(std::string(key) + " must be finite");
        v.push_back(value);
    }
    return v;
}

inline void ValidateEdges(const std::vector<double> &edges, const char *name)
{
    if (edges.size() < 2) throw std::runtime_error(std::string(name) + " needs at least two edges");
    for (size_t i = 0; i < edges.size(); ++i)
        if (!std::isfinite(edges[i]) || (i && edges[i] <= edges[i - 1]))
            throw std::runtime_error(std::string(name) + " must contain finite, strictly increasing edges");
}


// One centrality/eta cell; naming is independent of the number of cells.
struct BinInfo
{
    int centrality = 0, eta = 0;
    bool auau = false, single = true, split_eta = false;
    double centrality_low = 0, centrality_high = 0, eta_low = 0, eta_high = 0;
    std::string Name(const std::string &base) const
    {
        return base + "_" + std::to_string(centrality) + (split_eta ? "_eta" + std::to_string(eta) : "");
    }
    // The reference names its x_Jgamma histograms base_cent<c>.
    std::string CentName(const std::string &base) const
    {
        return base + "_cent" + std::to_string(centrality) + (split_eta ? "_eta" + std::to_string(eta) : "");
    }
    std::string Title() const
    {
        char text[160];
        if (single) std::snprintf(text, sizeof(text), "%.1f < eta < %.1f", eta_low, eta_high);
        else if (auau) std::snprintf(text, sizeof(text), "%g <= centrality < %g%%, %g %s eta < %g",
                                    centrality_low, centrality_high, eta_low, eta == 0 ? "<" : "<=", eta_high);
        else std::snprintf(text, sizeof(text), "pp inclusive, %g %s eta < %g", eta_low, eta == 0 ? "<" : "<=", eta_high);
        return text;
    }
};

class BinLayout
{
public:
    // The edges were checked by ValidateConfig when the configuration was loaded.
    explicit BinLayout(const Config &config) : auau_(config.system == "auau"), centrality_(config.centrality_bins), eta_(config.eta_bins) {}
    int nCentrality() const { return auau_ ? static_cast<int>(centrality_.size()) - 1 : 1; }
    int nEta() const { return static_cast<int>(eta_.size()) - 1; }
    bool singleCell() const { return nCentrality() == 1 && nEta() == 1; }
    int CentralityBin(double value) const
    {
        if (!auau_) return 0; // pp has an inclusive slot, without centrality selection.
        if (!std::isfinite(value) || value < centrality_.front() || value >= centrality_.back()) return -1;
        return static_cast<int>(std::upper_bound(centrality_.begin(), centrality_.end(), value) - centrality_.begin()) - 1;
    }
    int EtaBin(double value) const
    {
        // Preserve strict exterior cuts; shared interior edges belong to the higher bin.
        if (!std::isfinite(value) || value <= eta_.front() || value >= eta_.back()) return -1;
        return static_cast<int>(std::upper_bound(eta_.begin(), eta_.end(), value) - eta_.begin()) - 1;
    }
    BinInfo cell(int centrality, int eta) const
    {
        if (centrality < 0 || centrality >= nCentrality() || eta < 0 || eta >= nEta())
            throw std::out_of_range("histogram cell outside configured layout");
        BinInfo info;
        info.centrality = centrality;
        info.eta = eta;
        info.auau = auau_;
        info.single = singleCell();
        info.split_eta = nEta() > 1;
        if (auau_) {
            info.centrality_low = centrality_[centrality];
            info.centrality_high = centrality_[centrality + 1];
        }
        info.eta_low = eta_[eta];
        info.eta_high = eta_[eta + 1];
        return info;
    }
private:
    bool auau_;
    std::vector<double> centrality_, eta_;
};

inline std::set<std::pair<int, int>> ReadTowerList(const std::string &path)
{
    std::set<std::pair<int, int>> towers;
    if (path.empty()) return towers;
    std::ifstream input(path);
    if (!input) throw std::runtime_error("cannot open tower_mask_list " + path);
    std::string line;
    while (std::getline(input, line))
    {
        line = line.substr(0, line.find('#'));
        std::istringstream row(line);
        row >> std::ws;
        if (row.eof()) continue;
        int ieta, iphi;
        std::string extra;
        if (!(row >> ieta >> iphi) || ieta < 0 || ieta >= 96 || iphi < 0 || iphi >= 256 || (row >> extra))
            throw std::runtime_error("invalid tower-list row in " + path + ": " + line);
        towers.insert({ieta, iphi});
    }
    if (input.bad() || towers.empty()) throw std::runtime_error("empty or unreadable tower list " + path);
    return towers;
}
inline std::set<int> ReadRunList(const std::string &path)
{
    std::set<int> runs;
    if (path.empty()) return runs;
    std::ifstream input(path);
    if (!input) throw std::runtime_error("cannot open run_list_file " + path);
    std::string line;
    while (std::getline(input, line))
    {
        line = line.substr(0, line.find('#'));
        std::istringstream row(line);
        row >> std::ws;
        if (row.eof()) continue;
        int run;
        std::string extra;
        if (!(row >> run) || run <= 0 || (row >> extra))
            throw std::runtime_error("invalid run-list row in " + path + ": " + line);
        runs.insert(run);
    }
    if (input.bad() || runs.empty()) throw std::runtime_error("empty or unreadable run list " + path);
    return runs;
}

// The values that select a code path or size a histogram. A physics value is the user's business.
inline void ValidateConfig(const Config &c)
{
    if (c.system != "pp" && c.system != "auau") throw std::runtime_error("photonjet.system must be pp or auau");
    if (c.threshold_source != "formula" && c.threshold_source != "tree") throw std::runtime_error("photonjet.threshold_source must be formula or tree");
    ValidateEdges(c.eta_bins, "eta_bins");
    ValidateEdges(c.pT_bins, "pT_bins");
    ValidateEdges(c.pT_bins_truth, "pT_bins_truth");
    if (c.pT_bins_truth.front() > c.pT_bins.front() || c.pT_bins_truth.back() < c.pT_bins.back())
        throw std::runtime_error("truth pT bins must cover the reco pT range");
    if (c.system == "auau")
    {
        ValidateEdges(c.centrality_bins, "centrality_bins");
        if (c.centrality_bins.front() < 0 || c.centrality_bins.back() > 100)
            throw std::runtime_error("centrality must lie in [0,100]");
    }
    for (int cone : {c.cone_size, c.reco_cone_size})
        if (cone != 3 && cone != 4) throw std::runtime_error("PhotonJetTrees has isolation cones 3 (R=0.3) and 4 (R=0.4) only");
    ValidateEdges(c.xjgamma_bins, "xjgamma_bins");
    ValidateEdges(c.xjgamma_bins_truth, "xjgamma_bins_truth");
    for (const Config::Period &period : c.periods)
        if (period.lumi_fraction <= 0 || period.single_fraction <= 0 || period.single_fraction > 1 || period.reweight_file.empty())
            throw std::runtime_error("period " + period.name + " needs lumi_fraction > 0, 0 < single_fraction <= 1 and a reweight file");
    if (c.run_min > 0 && c.run_max > 0 && c.run_min > c.run_max)
        throw std::runtime_error("run_min exceeds run_max");
    for (int bit : c.trigger_used)
        if (bit < 0 || bit >= 64) throw std::runtime_error("trigger_used must contain bits in [0,63]");
    if (c.lumi_mb_bit >= 64 || (c.lumi_mb_bit >= 0 && (c.trigger_used.empty() || c.run_min <= 0 || c.run_max < c.run_min)))
        throw std::runtime_error("lumi_mb_bit needs a bit in [0,63], trigger_used and a run_min, run_max range");
    for (const Config::Sample &sample : c.sample_table)
        if (sample.name.empty() || sample.weight <= 0 || sample.low >= sample.high ||
            (sample.owner != "stitch_photon" && sample.owner != "leading_photon" && sample.owner != "leading_jet_r04"))
            throw std::runtime_error("sample_table entry " + sample.name + " needs a weight > 0, low < high and owner stitch_photon, leading_photon or leading_jet_r04");
    if (c.jet_input.empty()) throw std::runtime_error("photonjet.jet_input must name the jet collection");
    if ((c.tight_score_min >= 0) != !c.nontight_score_window.empty() || (c.tight_score_min >= 0 && c.threshold_source != "tree") ||
        (!c.nontight_score_window.empty() && (c.nontight_score_window.size() != 2 || c.nontight_score_window[0] >= c.nontight_score_window[1] ||
                                               c.nontight_score_window[1] > c.tight_score_min)))
        throw std::runtime_error("photonjet.tight_score_min and nontight_score_window [lo, hi) go together, in tree mode, with hi <= tight_score_min");
    const bool au_tree = c.threshold_source == "tree" && c.system == "auau";
    if (c.tight_score_line.empty() != c.nontight_score_line.empty() ||
        (!c.tight_score_line.empty() && (!au_tree || c.tight_score_min >= 0 || c.tight_score_line.size() != 2 || c.nontight_score_line.size() != 3)))
        throw std::runtime_error("photonjet.tight_score_line [a, b] and nontight_score_line [low, a, b] go together, in Au+Au tree mode, without tight_score_min");
    if (c.floor_score_gev < 0 || c.floor_score_gev >= 1 || (c.floor_score_gev > 0) != !c.floor_score_model.empty() ||
        (c.floor_score_gev > 0 && (c.system == "auau" ? (!au_tree || c.tight_score_line.empty()) : c.threshold_source != "formula")))
        throw std::runtime_error("photonjet.floor_score_gev (in GeV, below 1) and floor_score_model go together, with the formula lines in pp, "
                                 "tight_score_line and nontight_score_line in Au+Au tree mode");
    if (c.floor_score_gev > 0 && !std::ifstream(c.floor_score_model).good())
        throw std::runtime_error("cannot read photonjet.floor_score_model " + c.floor_score_model);
    if (!c.isolation_line.empty() && (!au_tree || c.isolation_line.size() != 3 || !(c.isolation_line[2] >= 0)))
        throw std::runtime_error("photonjet.isolation_line is [a, b, gap] with gap >= 0, in Au+Au tree mode");
    for (const std::vector<double> *weights : {&c.centrality_weights_signal, &c.centrality_weights_inclusive})
        if (!weights->empty() && (c.system != "auau" || weights->size() != 16 ||
                                  std::any_of(weights->begin(), weights->end(), [](double w) { return !(w > 0); })))
            throw std::runtime_error("photonjet.centrality_weights_signal and _inclusive need 16 positive weights, one per 5 % slice of 0-80 %, in Au+Au");
    for (const std::vector<double> *window : {&c.preselection_et1, &c.preselection_e11e33, &c.preselection_e32e35})
        if (!window->empty() && (window->size() != 2 || (*window)[0] >= (*window)[1]))
            throw std::runtime_error("photonjet.preselection_et1, _e11e33 and _e32e35 are [lo, hi] with lo < hi");
    const std::vector<double> &tv_edges = c.truth_vertex_weight_edges, &tv_weights = c.truth_vertex_weights;
    if ((!tv_edges.empty() || !tv_weights.empty()) &&
        (c.system != "auau" || tv_edges.size() != tv_weights.size() + 1 || !std::is_sorted(tv_edges.begin(), tv_edges.end()) ||
         std::adjacent_find(tv_edges.begin(), tv_edges.end()) != tv_edges.end() || std::any_of(tv_weights.begin(), tv_weights.end(), [](double w) { return !(w > 0); })))
        throw std::runtime_error("photonjet.truth_vertex_weights needs ascending edges and one positive weight per bin, in Au+Au");
    if (!c.truth_vertex_weight_histogram.empty() && (c.system != "auau" || c.truth_vertex_weight_histogram.size() != 2 || !tv_edges.empty()))
        throw std::runtime_error("photonjet.truth_vertex_weight_histogram is [file, histogram], in Au+Au, in place of truth_vertex_weights");
    if (c.truth_match != "assoc" && c.truth_match != "plink") throw std::runtime_error("photonjet.truth_match must be assoc or plink");
    if (!c.trigger_name.empty() && c.trigger_used.empty()) throw std::runtime_error("photonjet.trigger_name needs trigger_used");
    if ((c.centrality_offset != 0.5 && c.centrality_offset != 0) || (c.centrality_offset == 0 && c.system != "auau"))
        throw std::runtime_error("photonjet.centrality_offset is 0.5 (default) or 0 (Au+Au)");
    if (!(c.reco_max_ET > c.reco_min_ET)) throw std::runtime_error("reco_max_ET must exceed reco_min_ET");
    if (c.apply_trigger_eff_correction && (!(c.trigger_eff_p0 > 0 && c.trigger_eff_p0 <= 1) || c.trigger_eff_beta <= 0))
        throw std::runtime_error("trigger efficiency requires 0 < p0 <= 1 and beta > 0");
    if (c.trw_xmin >= c.trw_xmax || c.trw_clamp_min > c.trw_clamp_max)
        throw std::runtime_error("invalid response prior range");
    if (c.require_minimum_bias && c.system != "auau") throw std::runtime_error("photonjet.require_minimum_bias is for Au+Au");
    // A band of photonjet.mbd_calo_band_file carries its own vertex window (PhotonJetReader.h BandOf).
    if (c.mbd_calo_core_cut && (!c.require_minimum_bias || (c.mbd_calo_band_file.empty() && c.vertex_cut > 10)))
        throw std::runtime_error("photonjet.mbd_calo_core_cut was derived after the minimum-bias classifier at |z| < 10 cm");
    if (!c.mbd_calo_band_file.empty() && !c.mbd_calo_core_cut) throw std::runtime_error("photonjet.mbd_calo_band_file needs mbd_calo_core_cut");
    for (int flag : {c.apply_shower_shape_windows, c.require_prompt_class_2, c.apply_trigger_eff_correction, c.require_preselection, c.region_leaders, c.require_minimum_bias, c.mbd_calo_core_cut,
                    c.unfold_reweight, c.npb_cut_on, c.common_npb_cut_on, c.tower_mask_on, c.sample_weights, c.weta_on, c.wphi_on, c.et1_on, c.et2_on, c.et3_on, c.et4_on,
                    c.e11_to_e33_on, c.e32_to_e35_on, c.bdt_on, c.weta_fail, c.wphi_fail, c.et1_fail,
                    c.e11_to_e33_fail, c.e32_to_e35_fail, c.bdt_fail})
        if (flag != 0 && flag != 1) throw std::runtime_error("analysis switches must be 0 or 1");
}

inline Config LoadConfig(const YAML::Node &cfg)
{
    Config c;
    if (!cfg.IsMap() || !cfg["analysis"].IsMap() || !cfg["photonjet"].IsMap())
        throw std::runtime_error("configuration needs analysis and photonjet mappings");
    const YAML::Node a = cfg["analysis"];
    const YAML::Node pj = cfg["photonjet"];
    const YAML::Node co = a["common"], ti = a["tight"], nt = a["non_tight"];

    c.system = Get(pj, "system", c.system);
    c.threshold_source = Get(pj, "threshold_source", c.threshold_source);
    c.tight_score_min = Get(pj, "tight_score_min", c.tight_score_min);
    c.nontight_score_window = GetList<double>(pj, "nontight_score_window");
    c.score_branch = Get(pj, "score_branch", c.score_branch);
    c.tight_score_line = GetList<double>(pj, "tight_score_line");
    c.nontight_score_line = GetList<double>(pj, "nontight_score_line");
    c.isolation_line = GetList<double>(pj, "isolation_line");
    c.floor_score_gev = Get(pj, "floor_score_gev", c.floor_score_gev);
    c.floor_score_model = Get(pj, "floor_score_model", c.floor_score_model);
    c.require_preselection = Get(pj, "require_preselection", c.require_preselection);
    c.region_leaders = Get(pj, "region_leaders", c.region_leaders);
    c.require_minimum_bias = Get(pj, "require_minimum_bias", c.require_minimum_bias);
    c.mbd_calo_core_cut = Get(pj, "mbd_calo_core_cut", c.mbd_calo_core_cut);
    c.mbd_calo_band_file = Get(pj, "mbd_calo_band_file", c.mbd_calo_band_file);
    c.centrality_offset = Get(pj, "centrality_offset", c.centrality_offset);
    c.truth_match = Get(pj, "truth_match", c.truth_match);
    c.trigger_name = Get(pj, "trigger_name", c.trigger_name);
    c.truth_vertex_weight_histogram = GetList<std::string>(pj, "truth_vertex_weight_histogram");
    c.centrality_weights_signal = GetList<double>(pj, "centrality_weights_signal");
    c.centrality_weights_inclusive = GetList<double>(pj, "centrality_weights_inclusive");
    c.preselection_et1 = GetList<double>(pj, "preselection_et1");
    c.preselection_e11e33 = GetList<double>(pj, "preselection_e11e33");
    c.preselection_e32e35 = GetList<double>(pj, "preselection_e32e35");
    c.tower_mask_list = Get(pj, "tower_mask_list", c.tower_mask_list);
    c.tower_mask = ReadTowerList(c.tower_mask_list);
    if (const YAML::Node tv = pj["truth_vertex_weights"]) {
        c.truth_vertex_weight_edges = GetList<double>(tv, "edges");
        c.truth_vertex_weights = GetList<double>(tv, "weights");
    }
    c.apply_shower_shape_windows = Get(pj, "apply_shower_shape_windows", c.apply_shower_shape_windows);
    c.require_prompt_class_2 = Get(pj, "count_fragmentation_as_signal", c.require_prompt_class_2);
    c.jet_input = Get(pj, "jet_input", c.jet_input);
    c.sample_weights = Get(pj, "sample_weights", c.sample_weights);
    for (const YAML::Node &node : pj["periods"]) {
        Config::Period period;
        period.name = Get<std::string>(node, "name", "");
        period.lumi_fraction = Get(node, "lumi_fraction", period.lumi_fraction);
        period.single_fraction = Get(node, "single_fraction", period.single_fraction);
        period.reweight_file = Get<std::string>(node, "truth_vertex_reweight_file", "");
        c.periods.push_back(period);
    }
    for (const YAML::Node &node : pj["sample_table"]) {
        Config::Sample sample;
        sample.name = Get<std::string>(node, "sample", "");
        sample.owner = Get<std::string>(node, "owner", "");
        sample.weight = Get(node, "weight", sample.weight);
        const std::vector<double> window = GetList<double>(node, "window");
        if (window.size() != 2) throw std::runtime_error("sample_table: window of " + sample.name + " needs [low, high]");
        sample.low = window[0];
        sample.high = window[1];
        c.sample_table.push_back(sample);
    }

    c.vertex_cut = Get(a, "vertex_cut", c.vertex_cut);
    c.run_list_file = Get(a, "run_list_file", c.run_list_file);
    c.runs = ReadRunList(c.run_list_file);
    // Jets and x_Jgamma, with the pj_auau reference keys.
    c.jet_radius = 0.1 * Get(a, "jet_cone_size", 3);
    c.jet_eta_max = Get(a, "jet_eta", c.jet_eta_max);
    c.b2bjet_pT_min = Get(a, "b2bjet_pT_min", c.b2bjet_pT_min);
    c.b2bjet_dphi = Get(a, "b2bjet_dphi", c.b2bjet_dphi);
    c.xjgamma_bins = GetList<double>(a, "xjgamma_bins");
    c.xjgamma_bins_truth = GetList<double>(a, "xjgamma_bins_truth");
    if (c.xjgamma_bins_truth.empty()) c.xjgamma_bins_truth = c.xjgamma_bins;
    c.centrality_bins = GetList<double>(a, "centrality_bins");
    c.npb_cut_on = Get(a, "npb_cut_on", c.npb_cut_on);
    c.npb_score_cut = Get(a, "npb_score_cut", c.npb_score_cut);
    const int seed = Get(pj, "random_seed", static_cast<int>(c.random_seed));
    if (seed <= 0) throw std::runtime_error("random_seed must be positive: a zero seed would not be reproducible");
    c.random_seed = static_cast<unsigned int>(seed);
    c.run_min = Get(a, "run_min", c.run_min);
    c.run_max = Get(a, "run_max", c.run_max);
    // One bit or a list of bits.
    if (a["trigger_used"].IsSequence()) c.trigger_used = GetList<int>(a, "trigger_used");
    else if (a["trigger_used"]) c.trigger_used.push_back(Get(a, "trigger_used", 0));
    c.lumi_mb_bit = Get(a, "lumi_mb_bit", c.lumi_mb_bit);
    c.apply_trigger_eff_correction = Get(a, "apply_trigger_eff_correction", c.apply_trigger_eff_correction);
    c.trigger_eff_p0 = Get(a, "trigger_eff_p0", c.trigger_eff_p0);
    c.trigger_eff_mu = Get(a, "trigger_eff_mu", c.trigger_eff_mu);
    c.trigger_eff_beta = Get(a, "trigger_eff_beta", c.trigger_eff_beta);

    c.reco_min_ET = Get(a, "reco_min_ET", c.reco_min_ET);
    c.reco_max_ET = Get(a, "reco_max_ET", c.reco_max_ET);
    c.eta_bins = GetList<double>(a, "eta_bins");
    c.pT_bins = GetList<double>(a, "pT_bins");
    c.pT_bins_truth = GetList<double>(a, "pT_bins_truth");
    c.tower_mask_on = Get(a, "tower_mask_on", c.tower_mask_on);

    c.cone_size = Get(a, "cone_size", c.cone_size);
    c.reco_cone_size = Get(a, "reco_cone_size", c.cone_size);
    c.reco_iso_min = Get(a, "reco_iso_min", c.reco_iso_min);
    c.reco_iso_max_b = Get(a, "reco_iso_max_b", c.reco_iso_max_b);
    c.reco_iso_max_s = Get(a, "reco_iso_max_s", c.reco_iso_max_s);
    c.reco_noniso_min_shift = Get(a, "reco_noniso_min_shift", c.reco_noniso_min_shift);
    c.reco_noniso_max = Get(a, "reco_noniso_max", c.reco_noniso_max);
    c.mc_iso_scale = Get(a, "mc_iso_scale", c.mc_iso_scale);
    c.mc_iso_shift = Get(a, "mc_iso_shift", c.mc_iso_shift);
    c.truth_iso_max = Get(a, "truth_iso_max", c.truth_iso_max);

    c.cluster_escale = Get(a, "cluster_escale", c.cluster_escale);
    c.cluster_escale_nl_slope = Get(a, "cluster_escale_nl_slope", c.cluster_escale_nl_slope);
    c.cluster_escale_nl_ref_ET = Get(a, "cluster_escale_nl_ref_ET", c.cluster_escale_nl_ref_ET);
    c.eres_data_p0 = Get(a, "cluster_eres_data_p0", c.eres_data_p0);
    c.eres_data_p1 = Get(a, "cluster_eres_data_p1", c.eres_data_p1);
    c.eres_data_p2 = Get(a, "cluster_eres_data_p2", c.eres_data_p2);
    c.eres_mc_p0 = Get(a, "cluster_eres_mc_p0", c.eres_mc_p0);
    c.eres_mc_p1 = Get(a, "cluster_eres_mc_p1", c.eres_mc_p1);
    c.eres_mc_p2 = Get(a, "cluster_eres_mc_p2", c.eres_mc_p2);
    c.eres_all_clusters = Get(a, "cluster_eres_all_clusters", c.eres_all_clusters);
    c.eres_energy = Get(a, "cluster_eres_energy", c.eres_energy);

    c.common_e11_over_e33_min = Get(co, "e11_over_e33_min", c.common_e11_over_e33_min);
    c.common_e11_over_e33_max = Get(co, "e11_over_e33_max", c.common_e11_over_e33_max);
    c.common_wr_cogx_bound = Get(co, "wr_cogx_bound", c.common_wr_cogx_bound);
    c.common_weta_cogx_bound = Get(co, "cluster_weta_cogx_bound", c.common_weta_cogx_bound);
    c.common_npb_cut_on = Get(co, "npb_cut_on", c.common_npb_cut_on);
    c.common_npb_score_cut = Get(co, "npb_score_cut", c.common_npb_score_cut);

    c.t_weta_min = Get(ti, "weta_cogx_min", c.t_weta_min);
    c.t_weta_max_b = Get(ti, "weta_cogx_max_b", c.t_weta_max_b);
    c.t_weta_max_s = Get(ti, "weta_cogx_max_s", c.t_weta_max_s);
    c.t_wphi_min = Get(ti, "wphi_cogx_min", c.t_wphi_min);
    c.t_wphi_max_b = Get(ti, "wphi_cogx_max_b", c.t_wphi_max_b);
    c.t_wphi_max_s = Get(ti, "wphi_cogx_max_s", c.t_wphi_max_s);
    c.t_et1_min_b = Get(ti, "et1_min_b", c.t_et1_min_b);
    c.t_et1_min_s = Get(ti, "et1_min_s", c.t_et1_min_s);
    c.t_et1_max = Get(ti, "et1_max", c.t_et1_max);
    c.t_et2_min = Get(ti, "et2_min", c.t_et2_min);
    c.t_et2_max = Get(ti, "et2_max", c.t_et2_max);
    c.t_et3_min = Get(ti, "et3_min", c.t_et3_min);
    c.t_et3_max = Get(ti, "et3_max", c.t_et3_max);
    c.t_et4_min = Get(ti, "et4_min", c.t_et4_min);
    c.t_et4_max = Get(ti, "et4_max", c.t_et4_max);
    c.t_e11e33_min = Get(ti, "e11_over_e33_min", c.t_e11e33_min);
    c.t_e11e33_max = Get(ti, "e11_over_e33_max", c.t_e11e33_max);
    c.t_e32e35_min = Get(ti, "e32_over_e35_min", c.t_e32e35_min);
    c.t_e32e35_max = Get(ti, "e32_over_e35_max", c.t_e32e35_max);
    c.t_bdt_max = Get(ti, "bdt_max", c.t_bdt_max);
    c.t_bdt_min_intercept = Get(ti, "bdt_min_intercept", c.t_bdt_min_intercept);
    c.t_bdt_min_slope = Get(ti, "bdt_min_slope", c.t_bdt_min_slope);
    c.t_bdt_min_quad = Get(ti, "bdt_min_quad", c.t_bdt_min_quad);

    c.nt_weta_min = Get(nt, "weta_cogx_min", c.nt_weta_min);
    c.nt_weta_max = Get(nt, "weta_cogx_max", c.nt_weta_max);
    c.nt_wphi_min = Get(nt, "wphi_cogx_min", c.nt_wphi_min);
    c.nt_wphi_max = Get(nt, "wphi_cogx_max", c.nt_wphi_max);
    c.nt_et1_min = Get(nt, "et1_min", c.nt_et1_min);
    c.nt_et1_max = Get(nt, "et1_max", c.nt_et1_max);
    c.nt_et4_min = Get(nt, "et4_min", c.nt_et4_min);
    c.nt_et4_max = Get(nt, "et4_max", c.nt_et4_max);
    c.nt_e11e33_min = Get(nt, "e11_over_e33_min", c.nt_e11e33_min);
    c.nt_e11e33_max = Get(nt, "e11_over_e33_max", c.nt_e11e33_max);
    c.nt_e32e35_min = Get(nt, "e32_over_e35_min", c.nt_e32e35_min);
    c.nt_e32e35_max = Get(nt, "e32_over_e35_max", c.nt_e32e35_max);
    c.nt_bdt_min_intercept = Get(nt, "bdt_min_intercept", c.nt_bdt_min_intercept);
    c.nt_bdt_min_slope = Get(nt, "bdt_min_slope", c.nt_bdt_min_slope);
    c.nt_bdt_min_quad = Get(nt, "bdt_min_quad", c.nt_bdt_min_quad);
    c.nt_bdt_max_intercept = Get(nt, "bdt_max_intercept", c.nt_bdt_max_intercept);
    c.nt_bdt_max_slope = Get(nt, "bdt_max_slope", c.nt_bdt_max_slope);
    c.nt_bdt_max_quad = Get(nt, "bdt_max_quad", c.nt_bdt_max_quad);
    c.n_nt_fail = Get(a, "n_nt_fail", c.n_nt_fail);
    c.weta_on = Get(a, "weta_on", c.weta_on);
    c.wphi_on = Get(a, "wphi_on", c.wphi_on);
    c.et1_on = Get(a, "et1_on", c.et1_on);
    c.et2_on = Get(a, "et2_on", c.et2_on);
    c.et3_on = Get(a, "et3_on", c.et3_on);
    c.e11_to_e33_on = Get(a, "e11_to_e33_on", c.e11_to_e33_on);
    c.e32_to_e35_on = Get(a, "e32_to_e35_on", c.e32_to_e35_on);
    c.et4_on = Get(a, "et4_on", c.et4_on);
    c.bdt_on = Get(a, "bdt_on", c.bdt_on);
    c.weta_fail = Get(a, "weta_fail", c.weta_fail);
    c.wphi_fail = Get(a, "wphi_fail", c.wphi_fail);
    c.et1_fail = Get(a, "et1_fail", c.et1_fail);
    c.e11_to_e33_fail = Get(a, "e11_to_e33_fail", c.e11_to_e33_fail);
    c.e32_to_e35_fail = Get(a, "e32_to_e35_fail", c.e32_to_e35_fail);
    c.bdt_fail = Get(a, "bdt_fail", c.bdt_fail);

    const YAML::Node un = a["unfold"];
    c.unfold_reweight = Get(un, "reweight", c.unfold_reweight);
    if (un && un["truth_reweight"])
    {
        const YAML::Node tr = un["truth_reweight"];
        c.trw_formula = Get(tr, "formula", c.trw_formula);
        c.trw_params = GetList<double>(tr, "params");
        c.trw_xmin = Get(tr, "xmin", c.trw_xmin);
        c.trw_xmax = Get(tr, "xmax", c.trw_xmax);
        c.trw_clamp_min = Get(tr, "clamp_pT_min", c.trw_clamp_min);
        c.trw_clamp_max = Get(tr, "clamp_pT_max", c.trw_clamp_max);
    }
    // The photonjet block is ours, so a misspelt key is an error there.
    const std::set<std::string> keys = {"system", "threshold_source", "tight_score_min", "nontight_score_window", "score_branch", "tight_score_line",
        "nontight_score_line", "isolation_line", "require_preselection", "region_leaders", "require_minimum_bias", "mbd_calo_core_cut",
        "mbd_calo_band_file", "centrality_offset", "truth_match", "trigger_name", "centrality_weights_signal", "centrality_weights_inclusive", "preselection_et1", "preselection_e11e33",
        "preselection_e32e35", "tower_mask_list", "truth_vertex_weights", "truth_vertex_weight_histogram", "data_files_list", "sim_signal_files_list",
        "sim_inclusive_files_list", "apply_shower_shape_windows", "count_fragmentation_as_signal", "floor_score_gev", "floor_score_model",
        "random_seed", "jet_input", "sample_weights", "periods", "sample_table"};
    for (const auto &entry : pj)
        if (!keys.count(entry.first.as<std::string>()))
            throw std::runtime_error("unknown photonjet key: " + entry.first.as<std::string>());
    // The analysis block may come from a PPG12 or pj_auau config. Say once which of its keys are not read.
    std::string ignored;
    for (const std::pair<std::string, YAML::Node> block : {std::pair<std::string, YAML::Node>{"analysis", a}, {"analysis.tight", ti},
                                                            {"analysis.non_tight", nt}, {"analysis.common", co}, {"analysis.unfold", un}})
        for (const auto &entry : block.second)
            if (!ReadKeys().count(entry.first.as<std::string>()) && !entry.second.IsMap())
                ignored += " " + block.first + "." + entry.first.as<std::string>();
    if (!ignored.empty()) std::cout << "photonjet: config keys not read:" << ignored << "\n";
    ValidateConfig(c);
    return c;
}


} // namespace PJ
