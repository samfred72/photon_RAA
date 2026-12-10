// What the analysis sees: one Event that owns its photons, truth photons and jets.
// PhotonJetReader.h fills them from the eventTree of the collaborator_v2 PhotonJetTrees.
#pragma once
#include <RtypesCore.h>
#include <limits>
#include <vector>

namespace PJ {
struct Photon {
    Double_t photon_et = 0, photon_eta = 0, photon_phi = 0;
    Double_t bdt_score = 0;         // photon-ID score of photonjet.score_branch, or recomputed (photonjet.floor_score_gev)
    Double_t cent_value = std::numeric_limits<double>::quiet_NaN();   // the event's cent_value, for photonjet's score and isolation lines
    Int_t id_class = -1;            // the producer's photon ID: 3 tight, 1 non-tight, used by threshold_source tree
    Double_t iso = 0;               // isolation of the cone selected by analysis.reco_cone_size
    Int_t iso_class = -1;           // the producer's nominal isolation: 2 isolated, 0 non-isolated, used by threshold_source tree
    // Shower shapes in the shower definition of the photon-ID model (H70 in pp, H0 in Au+Au).
    Double_t weta = 0, wphi = 0, e11e33 = 0, et1 = 0, et2 = 0, et3 = 0, et4 = 0, e32e35 = 0;
    // Tower indices of the cluster centre, (int) of the stored raw centre, which is PPG12's ietacent/iphicent + 0.5.
    Int_t shower_center_eta_index = -1, shower_center_phi_index = -1;
    bool ppg12_masked = false;      // the producer's PPG12 tower mask (mask_phisymm_tight) at PPG12's cluster centre
    Double_t npb_score = 0;         // PPG12's NPB model (pho_npb_score)
    Int_t presel_active = -1;       // the producer's active photon preselection (pho_presel_active), 1 passes
    Double_t time = 0;              // energy-weighted cluster time [ns]
    // Simulation: position of the truth photon that made the cluster in the event's `truths`, -1 if none.
    Int_t truth_index = -1;
    Double_t truth_metric = std::numeric_limits<double>::quiet_NaN();   // photonjet.truth_match plink: the link's metric
    Double_t smearing_draw = 0;     // standard normal for the response smearing, set by InitRandom in signal simulation
};
struct TruthPhoton {
    Double_t truth_photon_pt = 0, truth_photon_eta = 0, truth_photon_phi = 0;
    Double_t truth_isolation = 0;   // the cone of analysis.cone_size
    Int_t prompt_class = 0;
};
// A reconstructed jet of the configured collection, or a truth jet. Truth jets come in the analysis
// radius and, for the sample windows of the jet samples, in R = 0.4.
struct Jet {
    Double_t pt = 0, eta = 0, phi = 0, radius = 0;
    // Not branches. See MatchJets.
    Int_t truth_index = -1;         // reconstructed jet: position of the matched truth jet in the event's `truth_jets`, -1 if none
    bool near_photon = false;       // truth jet: within dR < 0.2 of a truth photon, so it is the photon itself
};

struct Event {
    Int_t run = 0;
    ULong64_t scaled_trigger_bits = 0;
    Double_t vertex_z = 0, centrality = 0, total_calo_energy = 0, emcal_total_energy = 0, mbd_charge_sum = 0;
    bool mbd_calo_pass = true;   // photonjet.mbd_calo_core_cut: the total calorimeter energy lies inside the band at the MBD charge
    // Au+Au data from collaborator_v3: an event the minimum-bias classifier rejected before reconstruction (evt_reject_reason 1).
    // Its row only keeps the event count: trigger words and GL1 counters are 0, vertex and energies NaN.
    bool rejected = false;
    // Simulation only: the truth vertices of the hard scattering and, in double-interaction samples, of
    // the second collision. The producer's weight columns are not read, see Job::Weight.
    Double_t truth_vertex_z = std::numeric_limits<double>::quiet_NaN();
    Double_t truth_mb_vertex_z = std::numeric_limits<double>::quiet_NaN();
    // Simulation only: the generator sample of the file and CrossSectionWeights.h. Unknown samples get
    // weight 1 and an open window.
    Double_t sample_weight = 1;                       // cross section relative to the reference sample
    Double_t window_low = -1e9, window_high = 1e9;    // truth-pT window that keeps the samples from overlapping
    Double_t cluster_et_upper = 1e9;                  // jet samples: reconstructed photons above this belong to the next sample
    bool jet_sample = false;                          // the window is on the leading truth jet, else on the leading prompt truth photon
    bool stitch_window = false;                       // embedded samples: the window is on the generator-filter photon instead
    Double_t stitch_photon_pt = std::numeric_limits<double>::quiet_NaN();   // embedded simulation: that photon
    bool double_interaction = false;                  // a double-interaction sample
    // Data with analysis.lumi_mb_bit: the live count of that bit at this event and the run-averaged prescale
    // of the photon trigger (analysis.trigger_used[0]), for the luminosity (see PartExposure).
    ULong64_t lumi_live = 0;
    Double_t lumi_prescale = 0;

    // The objects of this event, in the order of the producer's arrays.
    std::vector<Photon> photons;
    std::vector<TruthPhoton> truths;   // simulation only
    std::vector<Jet> jets;             // the configured collection
    std::vector<Jet> truth_jets;       // simulation only
};
} // namespace PJ
