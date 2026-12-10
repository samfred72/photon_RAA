# PhotonJetTrees histogram makers

Two C++ event loops share plain objects, tree reading, selections, and histogram
booking. The package produces the photon spectra, the photon-jet observable x_Jgamma and
the event characterization of pj_auau/histMakers, nothing more.

| File in histmakers/ | Responsibility |
| --- | --- |
| PhotonJetObjects.h | Event, which owns its photons, truth photons, jets and truth jets. |
| PhotonJetReader.h | Read the eventTree of one part, one row per event, into Events: photons with their truth match, truth photons, jets and truth jets, and the sample from the part's metadata. |
| PhotonJetConfig.h | The Config struct: every value read from the YAML (cuts, binning, calibration, trigger, seed), its validation, and the centrality x eta bin layout. |
| PhotonJetSelection.h | Event/jet/photon cuts, ABCD classification, calibration, weights and smearing draws. |
| PhotonJetHistograms.h | Booking and writing primitives, and the event counter shared by both macros. |
| PhotonJetIO.h | Configure a job, read the input list and publish a ROOT file. |
| RecoEffCalculator_TTreeReader.C | Fill spectra, x_Jgamma, truth-efficiency counts and the matched responses. |
| EvtCharacter.C | Fill vertex, centrality, calorimeter energy, photon and jet characterization. |
| TriggerEfficiency.C | Data: photon-trigger efficiency of the candidates of minimum-bias events, and per-run trigger counts for the run quality. |
| FinalizeMerged.C | After hadd: check the event count, write the full manifest, build efficiencies and responses. |

Each macro declares and books its own histograms at the top of the file, one per line,
followed by the event loop with explicit Fill calls. To add an observable, add the member
and its booking line there and fill it in the loop. Every booked histogram is written.

## Run

Source the sPHENIX analysis environment first. Run from this directory.
Inputs are the collaborator_v2 PhotonJetTrees parts, see Inputs below.

~~~bash
./make_lists.sh        # lists/<system>_<product>.list from the release directories
~~~

Each list line is one path. A part is identified by its path (sample or run directory and
part-NNNNNN.root), so its identity does not depend on the list. The lists are not tracked by
git. Rebuild them once the production is complete.

A direct call processes a whole list in one process:

~~~bash
root -l -b -q 'histmakers/RecoEffCalculator_TTreeReader.C("configs/pp/config_pj_pp_nom.yaml","data")'
root -l -b -q 'histmakers/EvtCharacter.C("configs/pp/config_pj_pp_nom.yaml","data")'
~~~

The optional third argument is a ROOT file or a list of them, the fourth an output tag.
An existing output file is never overwritten.

For production, split a product into Condor jobs and merge when they are done:

~~~bash
./submit_photonjet.sh configs/pp/config_pj_pp_nom.yaml spectrum sim_signal 50   # 50 parts per job
./submit_photonjet.sh configs/pp/config_pj_pp_nom.yaml spectrum data 50 --local  # same chunks, run here
./merge_photonjet.sh  configs/pp/config_pj_pp_nom.yaml spectrum sim_signal
~~~

The core is spectrum (RecoEffCalculator_TTreeReader.C), events (EvtCharacter.C) or trigger
(TriggerEfficiency.C, data only), the product is data, sim_signal or sim_inclusive. Chunk lists go to
chunks/var_type/core_product/, job logs to logs/. A product can be submitted once per
var_type. Remove its chunk directory and outputs, or use a new var_type, to redo it.

merge_photonjet.sh refuses to merge unless every submitted chunk wrote its file, then
runs hadd and histmakers/FinalizeMerged.C. That macro checks that the merged cutflow
holds exactly the events of the chunks, writes the full input manifest, and builds the
efficiencies and the responses once from the merged counts.

Outputs are in output.directory: core_product_var_type[.chunkNNNNN].root, for example
spectrum_sim_signal_pj_pp_nom.root. Each file embeds its configuration and input manifest.

PPG12's cross section runs on the three merged spectrum outputs of a config that also names PPG12's
output files, as configs/pp/config_pj_pp_ppg12.yaml does:

~~~bash
./ppg12_yield.sh configs/pp/config_pj_pp_ppg12.yaml
~~~

histmakers/WritePPG12Inputs.C writes or links the four files CalculatePhotonYield.C reads
(data_histo, MC_efficiency, MC_efficiency_jet, MC_response, see the macro for the renamed
objects), then the script runs its closure and data passes as oneforall.sh does, giving
Photon_final_var_type[_mc].root.

The photon cross section, for pp and Au+Au alike, comes from histmakers/PhotonXsec.C and the xsec
block of the config: the leakage-corrected ABCD yield, corrected bin by bin from signal simulation and,
separately, unfolded (analysis.unfold.resultit Bayesian iterations) and divided by the efficiency of
what the unfolding gives back (h_truth_pT_in_range over the truth photons: eff_all also counts photons
reconstructed outside the reco range and leaves the edge bins low, by 23-31 % at 16-18 GeV in Au+Au).
The normalization is the luminosity (pp) or the events of each centrality class (Au+Au, exposure /
sigma_MB * sigma_inel * class width, times xsec.vertex_fraction for a vertex cut narrower than the trees'
60 cm and times xsec.minbias_efficiency, default 1, the share of the collisions that pass the minimum-bias
classifier), with R_AA against the pp output named in xsec.pp_reference,
R_AA of all classes together (h_raa_all: sigma_AA / (A^2 sigma_pp), no class split of T_AA) and R_CP
against the most peripheral class. A variation that changes only the xsec block, such as xsec.rbkg (the
background correlation in the ABCD relation), reads the spectra of the variation named in
xsec.spectra_var_type and needs no histogram pass of its own. xsec.sim_signal_file replaces the signal
simulation of the cross-section step: configs/pp/config_pj_pp_ppg12sim.yaml takes PPG12's own p+p simulation,
written by histmakers/ImportPPG12Simulation.C from the MC_efficiency and MC_response files named in
xsec.ppg12_simulation, and reproduces PPG12's cross section to 1 % at 10-32 GeV (the producer's simulation
leaves config_pj_pp_ppg12.yaml 1-2 % away, through the photon ID). plotting/plot_auau_raa.C draws the chain step by step (normalization,
ABCD counts, purity and leakage, efficiencies, response, unfolding and its iteration dependence, the pp
reference, spectra, R_AA, R_CP and, once PhotonClosure.C has run, the closure), one PDF per figure in the
sPHENIX style of the PPG12 paper figures (the shared plotting/sPhenixStyle.C, the paper's colors and markers),
into figures/auau_raa_<var_type>/ with the R_AA and R_CP values in values.txt. Its panels have two shapes:
long panels of 600 x 800 px, one per system side by side, and wide panels of 800 x 600 px, in pairs or 2 x 2:

The Au+Au working point is configs/auau/config_pj_auau_xsec_z10_presel_mask_mb_photon12_mbdcalo_cw_opentruth.yaml (user,
2026-10-27, "open truth(using all truth for leakage) should be the working point"). It is
config_pj_auau_xsec_z10_presel_mask_mb_photon12_mbdcalo_cw.yaml (user, 2026-10-25, "make sure the current nominal has the
reweight and the MBD/calo energy cut") with every truth E_T in the leakage and the unfolding (below). Both have the PPG19
note's photon trigger (user, 2026-10-21), the producer's MBD-calorimeter core cut, the simulation's centrality weighted to the data (user, 2026-10-23,
derived after the cut), |z| < 10 cm, the PPG19 note's preselection, the trees' photon-ID and isolation classes, the
tower list metadata/tower_masks/tower_mask_auau_common.txt (user, 2026-10-18, "adopt the mask, use |z| < 10 for now") and
the minimum-bias classifier (user, 2026-10-20). With photonjet.require_minimum_bias an event whose cent_mb_decision is not
1 has no centrality and is in no class. In data such an event has no centrality anyway (cent_value NaN), so the data
spectrum is unchanged by it. The embedded simulation gives such events a centrality, but they (6 %) have no Au+Au
underlying event (EMCal about 60 GeV in every class) and raised the central efficiency.

The trigger is bit 23, Photon 12 GeV + MBD NS >= 2, vtx < 150 cm, as in the note (its producer's TreeToHists selects
scaled bit 23). Bit 23 has that name in every run that names it and is enabled in 2090 runs. The exposure is
live(bit 14) over the bit-23 prescale, 5.40e10 minimum-bias events or 8.54 nb^-1 in 2091 runs. xsec.trigger_efficiency
is the note's Photon 12 GeV plateau, 0.89, and xsec.vertex_fraction the share of the bit-23 events, 0.5287 / 0.5323 /
0.5232 without the MBD-calorimeter cut (0.5295 / 0.5225 / 0.5048 inside its band, below). The simulation outputs do not
depend on the trigger. config_pj_auau_xsec_z10_presel_mask_mb.yaml is the same
selection on bit 22 (Photon 10 GeV + MBD, 7.88 nb^-1 in 2069 runs, 0.91, 0.5431 / 0.5515 / 0.5372), the working point
until 2026-10-21. It stays for comparison with config_pj_auau_xsec_z10_presel_mask.yaml (without the classifier, with
its R_bkg twin _rbkg) and config_pj_auau_xsec.yaml (|z| < 60 cm, no preselection, no mask).

The simulation's centrality is weighted to the data as in the PPG19 note (user, 2026-10-23, "we should also reweight
the simulation centrality distribution to match data"). photonjet.centrality_weights_signal and _inclusive hold
p_DATA / p_SIM per 5 % slice of 0-80 %, each the centrality distribution of the event's leading tight isolated candidate
at 15-35 GeV (h_centrality_tight_iso of _mb_photon12, unit area over 0-80 %), from the photon samples for the signal
simulation and from the jet samples for the inclusive one. The signal weights fall from 3.22 at 0-5 % to 0.041 at
75-80 %, close to the producer's frozen ones (3.32 to 0.043). Data take no weight, so
spectrum_data_pj_auau_xsec_z10_presel_mask_mb_photon12_cw.root links to _mb_photon12's. Against the unweighted
_mb_photon12 (unfolded, purity fit, 16-32 GeV), R_AA moves by +0.5 to -1.6 % in 0-20 and 20-50 % and by -4 to -6 % in
50-80 %, where the efficiency of the unfolded spectrum rises 4-6 %, and R_CP rises 4-5 %. _mb_photon12 stays for
comparison. The working point's weights are derived the same way on _mb_photon12_mbdcalo, the cut sample without
weights: signal 3.25 at 0-5 % to 0.038 at 75-80 % (inclusive 2.63 to 0.036), and
spectrum_data_pj_auau_xsec_z10_presel_mask_mb_photon12_mbdcalo_cw.root links to _mb_photon12_mbdcalo's.

The working point adds the producer's MBD-calorimeter core cut (user, 2026-10-20, "we also want to adapt this cut", in
the working point since 2026-10-25). histmakers/MbdCaloCoreCut.h is copied unchanged from
JustinBen0131/sPHENIX-IsolatedPhotonJet-Analysis 4f92903 (TreeToHists/src/MbdCaloCoreCut.h, docs/MBD_CALO_CUT.md).
With photonjet.mbd_calo_core_cut, an event whose calo_total lies outside mean +- 3.5 core sigma of the frozen band at
its mbd_charge_sum (cubics in Q/1000, Q in [0, 2120)) keeps its centrality but is not selected. In the simulation its
fiducial truth photons stay in h_truth_pT_selected, the denominator of the photon efficiencies, so the efficiency
includes the photon events the cut loses (0.2, 0.5-0.7 and 0.9-1.2 % in 0-20, 20-50 and 50-80 %, in eps_reco). The
band comes from the part's family, as the producer assigns it: meta/source dataset isSimEmbeddedInclusive (or
isSimInclusive) takes "jetsim", other simulation "phosim", data "data" (fitted on scaled bit 23, the working point's
trigger). The band was derived after the minimum-bias classifier at |z| < 10 cm, so the key needs require_minimum_bias
and vertex_cut <= 10. A band of photonjet.mbd_calo_band_file (DeriveMbdCaloBand.C on the band inputs of core mbdcalo,
which take the analysis.vertex_cut of their config) serves a vertex_cut up to the vertex_cut written in the file, 10 cm
when the file has none. On bit 23 it removes 0.6 / 8.1 / 13.6 % of the selected data events and 0.5 / 3.1 / 7.5 % of the
tight isolated photons (16-32 GeV) in 0-20 / 20-50 / 50-80 %, the exposure is unchanged. h_vertexz_centrality holds
only the events inside the band, and xsec.vertex_fraction is measured on them as for every config, 0.5295 / 0.5225 /
0.5048 (without the cut 0.5287 / 0.5323 / 0.5232): the removed events sit mostly near z = 0. The band is then applied
at 10 < |z| < 60 cm too, outside the |z| < 10 cm of its derivation. Keeping the share without the cut would lower R_AA
by 1.8 and 3.5 % in 20-50 and 50-80 %. Against _mb_photon12_cw (unfolded, purity fit) the cut moves R_AA by at most
1 % below 22 GeV in every class: the photon loss is offset by the lower vertex share and, in 50-80 %, a 1-2.5 % higher
purity fit. Above 22 GeV 50-80 % falls by 5-7 % and in its two sparse bins (26-28 and 28-32 GeV, 7 -> 5 and 7 -> 3
photons) by 17 and 45 %. Against _mb_photon12 (no cut, no weights) R_AA changes by -0.8 to -1.9 % (0-20 %), +0.4 to
-3.3 % (20-50 %), -4 to -5 % in 50-80 % below 22 GeV (the weights) and -0.6 to -4.7 % in 0-80 %, R_CP rises 3.5-5 %
below 22 GeV. config_pj_auau_xsec_z10_presel_mask_mb_mbdcalo.yaml (with _pfit and _pfit_rbkgbin twins) is the first
test of the cut on bit 22, with xsec.vertex_fraction kept from _mb. Its outputs predate the truth-denominator change.

The working point opens the truth range (user, 2026-10-26, "for the leakage we should not only using the photon within the
truth range but also out of the range right?", then "rerun the RAA with the fixed leakage"): pT_bins_truth 0, 12, ...,
32, 35, 1000 GeV, so a photon generated below 12 or above 35 GeV that reconstructs inside the reco bins counts as signal
in the leakage and the bin-by-bin correction, and enters the unfolding through an under- or overflow truth bin that is
not reported. Against _mbdcalo_cw (truth 12-35 GeV, unfolded, purity fit) R_AA moves by at most 0.1 % below 24 GeV and
by up to 0.9 % at 24-28 GeV, and drops by 2.4-2.6 % in every class at 28-32 GeV, where photons generated above 35 GeV
feed down, mostly through the unfolding. The leakage into B and D rises by 2-11 % there (most in 50-80 %), R_CP stays
within 0.2 %. _mbdcalo_cw (with _pfit and _pfit_rbkgbin) stays for comparison.

~~~bash
U=configs/auau/config_pj_auau_xsec_z10_presel_mask_mb_photon12_mbdcalo.yaml   # unweighted: the data, and the centrality distributions of the weights
./submit_photonjet.sh $U spectrum data 500; ./submit_photonjet.sh $U spectrum sim_signal 100; ./submit_photonjet.sh $U spectrum sim_inclusive 100
for p in data sim_signal sim_inclusive; do ./merge_photonjet.sh $U spectrum $p; done   # once the jobs are done
# xsec.vertex_fraction: per class, the h_vertexz_centrality events of the data output (1 cm bins) at |z| < 10 cm over those at |z| < 60 cm
# centrality weights: p_DATA / p_SIM per 5 % slice of h_centrality_tight_iso of the data and of each simulation (claude_tmp/auau_nominal_cutcw/derive_cw.C)
C=configs/auau/config_pj_auau_xsec_z10_presel_mask_mb_photon12_mbdcalo_cw_opentruth.yaml   # the working point (_mbdcalo_cw: truth 12-35 GeV)
./submit_photonjet.sh $C spectrum sim_signal 100; ./submit_photonjet.sh $C spectrum sim_inclusive 100
for p in sim_signal sim_inclusive; do ./merge_photonjet.sh $C spectrum $p; done
ln -s spectrum_data_pj_auau_xsec_z10_presel_mask_mb_photon12_mbdcalo.root ../results/photonjet/spectrum_data_pj_auau_xsec_z10_presel_mask_mb_photon12_mbdcalo_cw_opentruth.root
root -l -b -q "histmakers/PhotonClosure.C(\"$C\")"                                      # closure_pj_auau_xsec_z10_presel_mask_mb_photon12_mbdcalo_cw_opentruth.root
root -l -b -q 'histmakers/PhotonXsec.C("configs/pp/config_pj_pp_ppg12.yaml")'           # xsec_pj_pp_ppg12.root
root -l -b -q "histmakers/PhotonXsec.C(\"$C\")"                                         # xsec_pj_auau_xsec_z10_presel_mask_mb_photon12_mbdcalo_cw_opentruth.root
root -l -b -q "plotting/plot_auau_raa.C(\"$C\", \"configs/pp/config_pj_pp_ppg12.yaml\")"
~~~

The working point's purity-fit variant _mb_photon12_mbdcalo_cw_opentruth_pfit and its R_bkg twin
_mb_photon12_mbdcalo_cw_opentruth_pfit_rbkgbin read the spectra of
config_pj_auau_xsec_z10_presel_mask_mb_photon12_mbdcalo_cw_opentruth.yaml. Their versions with the truth range 12-35 GeV
are _mb_photon12_mbdcalo_cw_pfit and _mb_photon12_mbdcalo_cw_pfit_rbkgbin, without the cut _mb_photon12_cw_pfit and
_mb_photon12_cw_pfit_rbkgbin, without the cut and the weights _mb_photon12_pfit and _mb_photon12_pfit_rbkgbin. The
figures of the purity-fit working point go to
figures/auau_raa_pj_auau_xsec_z10_presel_mask_mb_photon12_mbdcalo_cw_opentruth_pfit_rbkgbin/ (plot_auau_raa.C with the _pfit and
_pfit_rbkgbin pairs of both systems, then plot_raa_cnm_nlo.C and plot_theory_xsec.C, as in the block below). The R_AA
cross-check appendix of the PPG19 note (2026-10-20) still uses the bit-22 versions without the cut and the weights,
_mb_pfit and _mb_pfit_rbkgbin, which read the spectra of
config_pj_auau_xsec_z10_presel_mask_mb.yaml. Both compare with the JETPHOX NLO
cold-nuclear expectation of NLO/auau (README.md there). The R_bkg systematic takes R_bkg bin by bin (user, 2026-10-20):
xsec.rbkg_file names the PhotonClosure.C output whose h_rbkg_<class> give R in every reco bin, in both systems
(config_pj_pp_ppg12_rbkgbin.yaml is the p+p reference of the Au+Au twin), in place of the constant fits of xsec.rbkg
(the _rbkg twins, kept). With xsec.purity_fit the fit is evaluated in every reco bin, so a bin whose leakage-corrected
purity drops to <= 0 (0-20 % at 22-24 GeV with R_bkg = 1.50) keeps A P_fit and stays out of the fit.
xsec.purity_fit_error: -1 or 1 takes the fit minus or plus its 68.3 % confidence band in place of the fit (PPG12's
fittingerror), the purity-fit variation, default 0. All figures go to
figures/auau_raa_pj_auau_xsec_z10_presel_mask_mb_pfit_rbkgbin/:

~~~bash
for c in configs/pp/config_pj_pp_ppg12.yaml configs/pp/config_pj_pp_ppg12_rbkgbin.yaml \
         configs/auau/config_pj_auau_xsec_z10_presel_mask_mb_pfit.yaml configs/auau/config_pj_auau_xsec_z10_presel_mask_mb_pfit_rbkgbin.yaml; do
  root -l -b -q "histmakers/PhotonXsec.C(\"$c\")"
done
O=figures/auau_raa_pj_auau_xsec_z10_presel_mask_mb_pfit_rbkgbin; X=/sphenix/user/shuhangli/ppg12/efficiencytool/results/photonjet/xsec_pj_auau_xsec_z10_presel_mask_mb_pfit
root -l -b -q "plotting/plot_auau_raa.C(\"configs/auau/config_pj_auau_xsec_z10_presel_mask_mb_pfit.yaml\", \"configs/pp/config_pj_pp_ppg12.yaml\", \"/sphenix/user/shuhangli/ppg12/efficiencytool/results/Photon_final_bdt_nom.root\", \"$O\", \"configs/auau/config_pj_auau_xsec_z10_presel_mask_mb_pfit_rbkgbin.yaml\", \"configs/pp/config_pj_pp_ppg12_rbkgbin.yaml\")"
root -l -b -q "plotting/plot_raa_cnm_nlo.C(\"$X\", \"$O\", \"../../NLO/auau/theory_table.txt\", \"_rbkgbin\")"   # raa_cnm_nlo.pdf
root -l -b -q "plotting/plot_theory_xsec.C(\"$X\", \"$O\", \"../../NLO/auau/theory_table.txt\", \"_rbkgbin\")"   # theory_xsec.pdf
~~~

histmakers/PhotonClosure.C checks that chain in simulation: the inclusive simulation (sim_inclusive, jets with
their prompt photons) plays the data, with the leakage, correction, response and efficiency from the signal
simulation, and its own truth is the answer. It gives per centrality class the true and ABCD purity, R_bkg of the
background clusters (the ABCD method takes 1) and the closure of the ABCD step, the correction step and both
together (bin-by-bin and unfolded), into closure_<var_type>.root. The Au+Au jet samples are stitched by the
leading R = 0.4 truth jet with the producer's auau_embedded_stitching.json cross sections over the events in
each window (photonjet.sample_table).

## Histograms and downstream spectrum inputs

Names follow [pj_auau/histMakers](https://github.com/bseidlit/pj_auau/tree/a9a9ea125ac54d5c2b609a40dad59cb12b755074/histMakers).
With one eta interval, centrality cell 0 writes the exact names below. Additional
centrality classes use _1, _2, etc.; efficiencies and everything with jets use cent1, cent2,
as the reference does. With multiple eta intervals, append _eta0, _eta1, etc. The C++ grid
remains histograms[centrality][eta]. Binning and selections come from our configuration.

| Output in cell 0 | Use |
| --- | --- |
| h_all_cluster_0, h_common_cluster_0, h_tight_cluster_0 | Reconstructed spectra at successive selection stages. |
| h_tight_iso_cluster_0, h_tight_noniso_cluster_0, h_nontight_iso_cluster_0, h_nontight_noniso_cluster_0 | ABCD regions A, B, C and D. |
| h_*_cluster_signal_0 | MC signal leakage in each ABCD region, within the configured reco/truth pT bounds. |
| h_*_cluster_background_0 | The complementary MC counts: total = signal + background, including bin errors squared. |
| h_*_cluster_notmatch_0 | Candidates without a matched fiducial signal truth photon; retained separately from the full background. |
| h_truth_pT_selected_0, h_truth_pT_reconstructed_0, h_truth_pT_isolated_0, h_truth_pT_identified_0 | Additive truth counts for the reconstruction, isolation and ID efficiencies. |
| h_truth_pT_0, h_truth_pT_vertexcut_0 | Fiducial truth photons in every in-window event, and in those with a reconstructed vertex inside analysis.vertex_cut: the vertex efficiency. |
| h_pT_reco_response_0, h_pT_truth_response_0, h_response_full_0 | Matched response inputs, including configured smearing/prior reweighting. |
| h_truth_pT_in_range_0 | The response's truth entries without the prior weight: tight isolated photons whose smeared ET is inside the reco range, the efficiency numerator of the unfolded spectrum. |
| h_all_cluster_signal_0, h_tight_cluster_signal_0, h_pT_reco_fake_0 | Signal before and after the tight ID, and tight isolated photons matched to a prompt truth photon that is not fiducial (outside the truth isolation). |
| h_tight_isoET_cent0_pt<i>, h_nontight_isoET_cent0_pt<i> | Isolation ET of tight and non-tight photons per analysis.pT_bins bin. |
| h_dphi_clusterJets_tight_cent0_pt<i> | Delta phi between a tight photon and every jet of the collection with pT > b2bjet_pT_min inside jet_eta, dR > 0.2. |
| h_<sel>_xjgamma_cent0 for all, common, tight and the four ABCD regions | x_Jgamma = jet pT / photon ET vs photon ET, see below. |
| h_<sel>_xjgamma_signal_cent0, h_<sel>_truthmatchreco_xjgamma_signal_cent0, h_<sel>_truthjet_xjgamma_signal_cent0 | Signal x_Jgamma with all back-to-back jets, with truth-matched jets only, and the truth x_Jgamma of the truth photon and its truth jets. |
| h_<region>_xjgamma_background_cent0 | x_Jgamma of the ABCD candidates that are not signal. |
| h_all_cluster_Et_max_b2bjet_0 | Signal photon ET vs the largest back-to-back jet pT. |
| h_jet_pT_response_cent0 | Reco / truth jet pT vs truth jet pT: every truth jet inside jet_eta takes the nearest reco jet inside jet_eta within dR < 0.2. |
| h_response_xjgamma_global_cent0, h_xjgamma_reco_response_cent0, h_xjgamma_truth_response_cent0 | The (x_Jgamma, ET) response of the leading photon: flattened matrix (truth global bin on x, reco on y), all reco entries (fakes included), all truth entries (misses included). |
| eff_reco_cent0, eff_iso_cent0, eff_id_cent0, eff_all_cent0, eff_vertex_cent0 | Weighted TEfficiency objects constructed after merging. |
| response_matrix_full_0, response_matrix_xjgamma_2d_cent0 | RooUnfoldResponse objects constructed after merging signal MC. |

All count histograms keep Sumw2. A truth photon is counted once per efficiency
stage; joint ID/isolation requires the same candidate. Reconstruction efficiencies
are conditional on selected reconstructed events. The matched response excludes
inefficiency, which remains in the separate truth counts. Neither efficiencies nor
responses are averaged across chunks: merge adds counts and constructs them once.
Direct macro calls write the additive counts. merge_photonjet.sh adds the derived objects.
Signal in an ABCD region means matched to a fiducial truth photon with the truth pT inside
analysis.pT_bins_truth and the photon ET inside analysis.pT_bins. The responses are gated on
the smeared ET only, as PPG12 does. Both cores also write h_vertexz of the selected events.

x_Jgamma follows the reference. The leading photon of the event (largest calibrated ET among
the accepted candidates) is the photon. Its back-to-back jets are the jets of the configured
collection with |eta| < analysis.jet_eta, |dphi| > analysis.b2bjet_dphi and
pT > analysis.b2bjet_pT_min. Each gives one entry at x_Jgamma = jet pT / photon ET, and a
photon without one gives an entry in the x underflow, so the ET projection still counts every
photon. The jet pT is the producer's energy-scale corrected pT (jetNN_pt, about 1.45 times the raw
pT), jets without a valid correction are left out. The reference's 1/0.65 stood in for that
correction and is not applied. The truth x_Jgamma
takes the truth jets of the same radius around the matched truth photon with the same cuts. A
reconstructed jet is truth-matched when a truth jet of the same radius lies within dR < 0.2,
truth jets within dR < 0.2 of a truth photon being the photon itself and excluded (MatchJets).
The reference books h_all_xjgamma_signal, h_all_truthjet_xjgamma_signal and the
_xjgamma_background histograms but never fills them. Here they are filled with the definitions
above. For the (x_Jgamma, ET) response the reco and truth x_Jgamma values of a tight isolated
leading signal photon are paired largest with largest. The pairs fill the flattened matrix with
global bin = pT bin * number of x_Jgamma bins + x_Jgamma bin + 1 (pT slow, x_Jgamma fast, as
RooUnfold flattens a TH2), unpaired reco values are fakes and unpaired truth values are misses.
FinalizeMerged transposes the matrix into RooUnfold's orientation and constructs
response_matrix_xjgamma_2d_cent<c> from the three histograms, which reproduces a response
filled event by event with Fill, Fake and Miss exactly (checked, contents, errors and unfolded
result). The reference's h_xjgamma_reco_response and h_xjgamma_truth_response are empty binning
templates, ours hold the measured and truth entries. Jet samples drop reconstructed photons above
the sample's cluster_ET_upper of CrossSectionWeights.h, as PPG12 does. The jet pT response has
no eta cell, it goes with the first eta bin.

Both cores write cutflow and h_event_counts. The latter has centrality-bin index
on x and read / selected / selected weighted on y, with rejected centralities in
x underflow. Counts are per event and are independent of the number of eta bins.

EvtCharacter follows pj_auau/histMakers/EvtCharacter.C: the same histogram names, binning and
selections. Clusters need E_T >= 10 GeV, eta inside analysis.eta_bins and, when
analysis.npb_cut_on is set, npb_score >= analysis.npb_score_cut (the Au+Au trees have no NPB
score). They fill h_cluster_pt_above10, h_cluster_eta_phi, h_cluster_ieta_iphi and, per
analysis.pT_bins bin, h_iso_vs_cent_pt<i>, h_cluster_yield_vs_cent_pt<i> and
h_dphi_clusterJets_cent<c>_pt<i> (jets with pT >= 10 GeV, |eta| <= analysis.jet_eta and
dR > 0.2 from the cluster). Events with such a cluster fill h_centrality_with_cluster10, h_jet_pt (every jet of
the configured collection) and h_jet_eta_phi (pT >= 8 GeV). Event histograms are h_vertexz,
h_vertexz_no_vertexcut_unweighted (after the trigger, before the vertex cut), h_centrality,
h_cent_fine, h_totalEMCal_energy (unweighted), h_totalEMCal_energy_weight,
h_totalEMCal_energy_vs_cent and h_mc_full_weight. Per-run histograms h_clusters_per_run,
h_clusters_per_5runs and h_avg_totalEMCal_energy_per_run have one bin per run between
analysis.run_min and analysis.run_max. pp has no centrality, so the reference's placeholder 50
is used on every centrality axis.

Not in the reference, EvtCharacter also fills PPG12's tower acceptance maps (RecoEff's
h_etaphi_tower_<level>) for the hot and cold tower scan: h_tower_<level>_cent<c>_vtx<v>, the centre
tower (shv_center_eta_index, shv_center_phi_index) of every photon the spectra accept, against its
E_T (9, 12, 16, 20, 24, 28, 32 GeV edges), at the levels all, common, tight and the four ABCD regions,
per centrality class and vertex class (|z| <= 10 cm, beyond). Summed over towers they equal the
spectrum core's h_<level>_cluster histograms. histmakers/MakeTowerMask.C turns one level of them into
a tower list.

Differences from the reference, all forced by the trees. The weight is Job::Weight below (the
reference uses its stored weight and vertex reweight). h_Psi2 and h_Psi2_vs_jetPt are booked
but not filled, because ue_psi2 is NaN in pp and identically 0 in Au+Au. h_scaler_per_run and
h_scaler_per_5runs are booked but not filled: the trees hold no per-event scaler, and a per-run
maximum cannot be added up when chunks are merged. h_cluster_time_et takes the producer's
energy-weighted cluster time (pho_time_ns). Four histograms are ours and not in the reference:
calo_energy, photon_multiplicity, isolation and bdt_score, filled for the same clusters.

Each part holds three jet radii, and in Au+Au two collections per radius (jetNN background
subtracted, jetunsubNN not). The reader takes the collection whose input identity is
photonjet.jet_input (towerinfo_calib in pp, towerinfo_sub1 in Au+Au) in the radius of
analysis.jet_cone_size (3 is R = 0.3), named in the part's meta/collections. analysis.jet_eta is
the jet acceptance. Truth jets are read for simulation in the same radius and in R = 0.4, the
sample windows of the jet samples need those.

The config and the input manifest are embedded in every output. The parts keep their own
metadata in meta/ (sample, production settings, trigger names and prescales, photon-ID and
isolation definitions). It is not copied into the histogram files.

The response is smeared for the data-simulation resolution difference with one standard
normal per reconstructed photon, drawn event by event in file order from a generator seeded by
photonjet.random_seed and a hash of the part's path. The draws therefore do not depend on the
cuts or on how a list is split into jobs.

## Inputs

The collaborator_v2 PhotonJetTrees (producer schema RJEventTreeV1, ana.568) under
/sphenix/tg/tg01/bulk/jbennett/thesisAna/recoiljets/collaborator_v2/: pp_sim/<sample>/,
pp_sim/DI/<sample>_double/ and auau_sim/<sample>/ for simulation, pp_data/<run>/ and
auau_data/<run>/ for data, each with part-NNNNNN.root files of one source file (1000 simulated
events). One directory holds one generator sample, so make_lists.sh puts the photon samples and
their DI partners in the signal list and the jet samples and theirs in the inclusive list. The DI
weight carries the period's double-interaction fraction (Job::Weight).

Each part has one eventTree row per event, every object as an array with its own counter
branch, and JSON metadata in meta/. The reader takes from it: event run, trig_scaled, vtx_z,
cent_value, calo_total, calo_emcal and the truth vertices; per photon pho_et/eta/phi,
pho_bdt_score, pho_id_class, the isolation witness of the analysis cone (isow_*, one per cone and
photon in the order of meta/constants), the shower shapes of the photon-ID model's definition
(shv_*, one view per definition and photon: H70 in pp, H0 in Au+Au), the NPB score
(pho_npbcap_raw_score, PPG12's NPB model), the cluster time and the truth association; the truth
photons and the jets of the configured collection. On the same events the photon kinematics, BDT
score, NPB score, isolation and H70 shower shapes are identical to the v21 exports' columns, and
every photon, truth and in-range spectrum histogram of the v21 code is reproduced exactly. Below
7 GeV pho_bdt_score is not filled in pp, so photons there are never tight. In Au+Au cent_value k
is the (k-1)-k % slice (sPHENIX CentralityReco stores division i as i+1, so k runs from 1, never 0):
the reader takes its centre, k - 0.5, and the [lo, hi) classes of analysis.centrality_bins hold the
labels lo+1 .. hi.

In simulation the truth match of a photon is the producer's association (pho_assoc_state 2): the
cluster's dominant primary is the truth photon at pho_assoc_truthpho. Unlike the distance match of
the v21 recoTruthLinks it survives a wrong reconstructed vertex: in a DI photon part 94, 96 and 74 %
of the fiducial truth photons are matched at a vertex error below 3, 3-20 and above 20 cm (v21: 0 %
above 20 cm). Jets are matched geometrically (MatchJets, dR < 0.2), Jet::truth_index is a position
in the event's truth jets. Truth isolation uses the cone of analysis.cone_size (3 in every config),
the reconstructed isolation that of analysis.reco_cone_size, cone_size unless set. In pp the stored
cones are topo-cluster cones, PPG12's use_topo_iso definition: the ET of the TOPOCLUSTER_ALLCALO
clusters inside the cone (the isoc_* rows) minus the photon ET once (isolation.method topocluster in
meta/chunks/*/objects/configuration). In Au+Au they are underlying-event subtracted tower cones
(method sub1). config_pj_pp_ppg12.yaml takes R = 0.4, PPG12's use_topo_iso 2.

analysis.common.npb_cut_on requires npb_score > npb_score_cut in the common cuts, as PPG12 and the
reference do. analysis.tower_mask_on drops, in data and simulation, every cluster the producer flags
in pho_ppg12_tower_mask_state: PPG12's mask_phisymm_tight of tower_masks_bdt_nom.root (the same
sha256) at PPG12's cluster centre. On 4662 clusters of run 52466 matched to PPG12's own data
slimtree the flag equals PPG12's mask exactly. analysis.tower_mask_file and tower_mask_name are not
read. photonjet.tower_mask_list also drops, in data and simulation, every cluster whose centre tower
(shv_center_eta_index, shv_center_phi_index) is a row "ieta iphi" of that text file, as
MakeTowerMask.C writes it from the tower maps of EvtCharacter. The stored centre indices
(shv_center_*_index) truncate the raw centre, which is PPG12's ietacent/iphicent plus half a tower,
so they do not select PPG12's masked towers.

The stored cone sums are raw in simulation, as in v21 (identical values, and equal to the cone's
topo-cluster ET minus the photon ET with no correction), although the part metadata says the
simulation correction is already in. The PPG12 correction mc_iso_scale, mc_iso_shift (1.2, 0.1 in
pp) is therefore applied by Classify in formula mode. threshold_source tree takes the producer's classes:
pho_id_class (3 tight, 1 non-tight) and pho_iso_class (2 isolated, 0 non-isolated). In Au+Au these are
the PPG19 note's photon ID (tight above the 70 % working point in centrality, 0.6927 + 0.00105 C, non-tight
between 0.1 and the 80 % one, 0.6072 + 0.00130 C, defined for 15 <= ET < 35 GeV and 0-80 %) and isolation (the R = 0.3 SUB1 cone below
3.219 - 0.02459 C GeV, the 80 % line of auau_isolation_wp80.json, non-isolated 0.8 GeV above it). The
per-photon isow_threshold columns hold an older line (5.97 - 0.0507 C, no gap) and are not read.
The NPB (NCB) score is pho_npb_score, one per photon in every product, PPG12's model. The capture list
pho_npbcap_* carries the same score but is not aligned with the photons in Au+Au data (another length
in 15 % of the events with photons), so it is not read.

The per-photon arrays need the layout in meta/constants (the order of the cones and shower views). A
part glued from several chunks carries its first chunk's constants, which lack the layout when that
chunk holds no photon (about 21 % of the Au+Au data parts, the only multi-chunk product). The reader
then takes the layout from the first chunk that has it, which meta/consolidation keeps for every chunk.

Photons and jets are stored only for events with the reconstructed vertex inside 60 cm, truth in
every event, so the vertex efficiency still works and no vertex cut wider than 60 cm is possible.
The pp export holds photons from 5 to 40 GeV, Au+Au data from 12 GeV.

Simulation weights follow PPG12 and use nothing from the producer's weight columns. Each part
names its generator sample in meta/source (run28_photonjet10, run28_jet12, run28_jet12_double,
...). CrossSectionWeights.h gives the sample's cross-section
ratio and its truth-pT window, on the leading prompt truth photon for photon samples and on the
leading R = 0.4 truth jet for jet samples. Events outside the window belong to another sample and
are dropped, the others get

    weight = sample weight * sum over periods ( lumi_fraction * SI or DI fraction * truth-vertex reweight )

with the periods, fractions and reweight.root files in photonjet.periods (Job::Weight). The vertex
efficiency is h_truth_pT_vertexcut over h_truth_pT: in-window events with a reconstructed vertex
inside analysis.vertex_cut over all in-window events, built as eff_vertex after the merge. The
producer's own active-state flag agrees with our window for 99 % of events with a vertex, the rest
have their leading prompt photon beyond |eta| = 1.5, which PPG12 counts and the producer does not.
Samples outside CrossSectionWeights.h come from photonjet.sample_table: the Au+Au embedded photon
samples own their events by the generator-filter photon (embdiag_stitch_photon_pt, Photon12 [12, 20),
Photon20 above 20 GeV) and an owned event weighs 1 / (summed generator luminosity of its sample), from
the producer's auau_embedded_stitching.json. The embedded jet samples are not in the table yet. With
photonjet.sample_weights 0 every simulation event has weight 1 and no window.

Luminosity. With analysis.lumi_mb_bit the data spectra carry h_exposure_run: per run, the live count of
that minimum-bias bit over each part (gl1_live at the part's first and last stored event) divided by the
run-averaged prescale of trigger_used[0] (meta/trigger_run_info). Summed and divided by the minimum-bias
cross section it is the luminosity of exactly the parts processed. In pp, bit 10 over the Photon 4 GeV
prescale reproduces Joey's uncorrected per-run luminosity to 1 %.

Configs. configs/pp/config_pj_pp_nom.yaml keeps the PPG12 analysis block, plus the pj_auau keys
for jets and x_Jgamma. configs/pp/config_pj_pp_ppg12.yaml is PPG12's nominal config_bdt_nom.yaml
with its analysis block as it is (bins 10-36 GeV, NPB cut, tower mask), reco_cone_size 4, the jet
keys and PPG12's output files, for the PPG12 cross section. configs/auau/config_pj_auau_nom.yaml is the analysis block of the pj_auau
reference nom.yaml with three marked changes (bdt_on 1 and n_nt_fail 0 for a BDT-based photon ID
placeholder, trigger_used [22]) and our resolution parameters and run range added. Keys of a
shared analysis block that this code does not read are listed once at start-up. The photonjet
block holds what those configs cannot express: system, part lists, threshold_source, the jet
collection, sample_weights and periods.

Three photonjet keys reproduce the ABCD of the PPG19 note's photon purity (the producer's nominal
TreeToHists profile). require_preselection adds the producer's active preselection (pho_presel_active,
in Au+Au e11/e33 < 0.98, 0.6 < et1 < 1, 0.8 < e32/e35 < 1, weta < 0.6) to the common selection.
region_leaders keeps in each ABCD region only the highest-ET photon of the event, for the signal
counts, the efficiency and the response too. centrality_weights_signal and centrality_weights_inclusive
weight the simulated events by their 5 % centrality slice of 0-80 % (p_DATA / p_SIM of each sample
family, from the h_centrality of the selected events). configs/auau/config_pj_auau_xsec_note_nocw.yaml
uses the first two with the note's |z| < 10 cm. The embedded simulation overlays bit-12 events (|vtx| <
10 cm online), so its vertices are narrower than the photon-triggered data's (rms 8.5 against 15.2 cm):
its vertex efficiency does not apply to data, and xsec.vertex_fraction, measured in data, takes its place.

Six more keys take the producer's remaining conventions, so that our chain gives the PPG19 note's purity exactly (user,
2026-10-23, "Do a test to use the same binning and cut as the note and see if the purity can be identical").
photonjet.centrality_offset 0 takes the label cent_value itself as the centrality, so a class [lo, hi) holds the labels
lo .. hi-1 and a weight slice is floor(cent_value / 5) (the default 0.5 puts label k at the centre of its (k-1)-k %
slice). photonjet.truth_match plink takes the truth photon of a cluster from its final reco-truth link (plink_class 0),
not from pho_assoc_state 2, and with region_leaders a truth photon is signal in one region only, that of its leader with
the smallest link metric. photonjet.truth_vertex_weight_histogram [file, histogram] weights the simulation by
TH1::Interpolate of the histogram at the truth vertex, 0 outside its axis. analysis.reco_max_ET drops candidates at or
above it, so the region leaders come from 15 <= E_T < 35 GeV only. photonjet.trigger_name finds the data trigger by its
name in each part's trigger table and needs an initial prescale >= 0; this drops run 71225 (no trigger names) and the
runs whose Photon 12 trigger was off at the start of the run (69619, 69621, 76194, 77457). The note's leakage counts every
isolated prompt truth photon whatever its truth E_T, so pT_bins_truth starts at 0. configs/auau/config_pj_auau_xsec_notepurity.yaml
(the note's purity bins 15-17, 17-19, 19-21, 21-23, 23-25, 25-35 GeV, its photon ID, isolation and preselection, bit 23,
|z| < 10 cm, the producer's frozen weights at full precision) gives the note's leakage, and
configs/auau/config_pj_auau_xsec_notepurity_pkg.yaml (with trigger_name and the package's runs, without its excluded run
68531) its data counts in all 72 cells and its raw and corrected purity to 4e-7. Our working point keeps the runs whose
trigger was enabled during the run: their exposure is right, since the run-averaged prescale is live / scaled over the
whole run (run 69621: the parts without a bit-23 event hold 30.8 % of the bit-14 live count, 1 - 1/1.4548 = 31.3 %).

A purity cross-check puts the note's photon cut, E_T bins and simulation matching on the working point's event selection and
centrality conventions (user, 2026-10-26: "use note's photon cut, but use our event selection, use our centrality cut, use
note't binning", then "use the purity as a cross-check", the working point staying config_pj_auau_xsec_z10_presel_mask_mb_photon12_mbdcalo_cw.yaml, since 2026-10-27 its open-truth version,
"with the MBD-calo cut and centrality reweighting, the reweighting should be after the MBD-calo cut"). Its configs are
configs/auau/config_pj_auau_xsec_z10_presel_mask_mb_photon12_mbdcalo_notephoton.yaml (unweighted) and _notephoton_cw (+ _pfit,
_pfit_rbkgbin): photonjet.score_branch pho_bdt_score_nominal_retrained_v1 with the note's tight and non-tight lines, isolation
3.059 - 0.0236 c with the 0.8 GeV gap (the line of the note's figures, while its text quotes the frozen 3.22 - 0.0246 c of the
trees' isolation class), region leaders among 15-35 GeV, plink, the producer's truth-vertex weight and truth bins from 0. The
retrained score exists only in the 2,108 runs of the producer's v8 package (lists/auau_data_tth_v8.list), so its data have
8.12 nb^-1. Against the note in the same bins its raw purity differs only through our event selection (MBD-calorimeter cut,
tower mask, centrality classes on the true percentile, every bit-23 run). Its corrected purity lies 0.01-0.07 above the note's
in 0-50 %, because the leakage fractions are 2-10 % higher, about half of that from the simulation's minimum-bias classifier,
which the note's text requires and its figures' package does not apply. Its p+p reference is config_pj_pp_ppg12's cross
section re-integrated into the note's bins (histmakers/RebinReference.C): configs/pp/config_pj_pp_ppg12_notebins.yaml, the same
chain run in those bins, puts its purity fit at 1 in the wide 25-35 GeV bin (PPG12's 0.90) and that bin 13 % high. Unfolded
R_AA (purity fit), 15-17 -> 25-35 GeV: 1.15 -> 0.74 (0-20 %), 1.27 -> 0.80 (20-50 %), 1.45 -> 0.57 (50-80 %), 0-80 %
1.20 -> 0.75. The twins _notephoton_cw_assoc (+ _pfit) take the trees' association instead of the link
(claude_tmp/auau_notephoton/match_study compares the two photon by photon): both give the same truth photon to 86-99 % of the
region leaders, and the rest is signal for neither (association only, truth photons outside the fiducial definition) or soft
collinear truth photons (link only, 0.04-0.15 %), so R_AA moves by less than 0.1 %.

Data events are selected by analysis.trigger_used against trig_scaled (the GL1 scaled bits,
named in meta/trigger_selection). There is no separate minimum-bias gate. In Au+Au bit 12 is MBD
N&S >= 2 with |vtx| < 10 cm, bit 14 the same with |vtx| < 150 cm, and bits 22 and 23 are Photon 10 GeV
and Photon 12 GeV + MBD with |vtx| < 150 cm. Bit 30, the pp Photon 4 GeV bit, never fires there. The
Au+Au working point selects bit 23 alone, the PPG19 note's sample, and PhotonXsec.C divides by its
plateau efficiency (xsec.trigger_efficiency 0.89, the note's trigger study). The older Au+Au configs
select bit 22 with 0.91.

histmakers/TriggerEfficiency.C measures that efficiency for the analysis photons (user, 2026-10-27, after a review
found that 0.89 is the note's maximum-cluster plateau over another run list). A minimum-bias event holds scaled bit 12
or 14, both inside the MBD condition of bit 23, and passes the spectrum's event selection without its trigger. Each of
its candidates fills h_trig_all_ref<bit>_<level> and, when the live bits hold analysis.trigger_used[0], also
h_trig_fired_ref<bit>_<level> (run x E_T x centrality, levels accepted, tight and tight_iso). The trees keep every
event with a photon candidate and only a fraction of the others, so a minimum-bias event with an analysis photon is
always there. Per run the output also holds the GL1 live and scaled counts of bits 12, 14 and the photon trigger over
the parts (last minus first event, as the exposure), h_exposure_run as in the spectrum, and the photon-triggered events,
those outside the MBD-calorimeter band and their region-A candidates per class. On chunk 00500 of the working point
its events read and selected per class, its exposure per run and its region-A counts equal the spectrum's. Weighting
each run by its exposure over the reference bit's scaled count gives every run its share of the analysis yield.

~~~bash
./submit_photonjet.sh $C trigger data 500; ./merge_photonjet.sh $C trigger data   # trigger_data_<var_type>.root
~~~

Over all 2091 runs with bit 23 the tight isolated candidates at 16-32 GeV give 0.973 / 0.970 / 0.951 in 0-20 / 20-50 /
50-80 % with reference bit 12, flat in E_T within 0.5 % from 15 GeV. Without the runs whose trigger was dead, which
fired like a minimum-bias trigger, or whose trees or calorimeter failed (1961 runs, 95 % of the exposure) they are
0.982 / 0.979 / 0.966. Bit 14 agrees period by period, but its prescale varies too much for a precise average.
xsec.trigger_efficiency takes one value or one per class. The _oddbins_trigeff configs (+ _pfit, _pfit_rbkgbin) apply
the all-run values to the spectra of _oddbins, which hold all runs.

xsec.minbias_efficiency (one value or one per class) is for collaborator_v4: its minimum-bias classifier keeps three of
the five MBD time groups of the collisions (about 5 ns apart), the exposure is the scaler count of bit 14 over all
five, and the simulation passes the classifier at a rate of 1.0000, so nothing else in the chain accounts for the
loss. config_pj_auau_v4pre_floor200_pfit_mbeff.yaml takes 0.90 (+- 0.01): 9.6 % of the photon-trigger rows of the
set lie outside the time windows (8.9 / 10.6 / 10.9 % by calorimeter class, every 150th part of 1,398 runs).
The v2 trees keep all five groups, so the configs on them carry no such factor.

The config_pj_auau_v4pre_z30_* configs (user, 2026-12-01) take |z| < 30 cm in place of 10 cm, beside the 10 cm ones:
the band from band inputs at 30 cm (config_pj_auau_v4pre_z30_band.yaml, mbd_calo_band_v4pre_z30.yaml), the centrality
weights, the vertex share (|z| < 30 cm of |z| < 60 cm) and the trigger efficiency measured on the 30 cm selection. The
embedded simulation is narrower in z than the data (rms 12 against 15 cm, its reconstructed vertex is its truth vertex),
so photonjet.truth_vertex_weights weights its vertex to the data's in 1 cm bins inside the window, the mean of the three
classes of p_DATA(z) / p_SIM(z).
The working point is config_pj_auau_v4pre_z30_floor200.yaml with its _pfit and _pfit_intime twins: vertex share
0.9449 / 0.9397 / 0.9320 and trigger efficiency 0.9740 / 0.9698 / 0.9673 in 0-20 / 20-50 / 50-80 % (reference bit 12,
whose online vertex condition is |z| < 10 cm, and 0.975 / 0.979 / 0.990 with the prescaled bit 14 on the same selection).
Its data spectrum is a link to the one of _z30_nocw_floor200. The Au+Au statistical errors fall by a quarter against
10 cm, and the unfolded R_AA over the 10 cm one, averaged over 17-31 GeV with the uncorrelated part of the errors
(_pfit_intime), is 0.997 +- 0.007 / 0.978 +- 0.011 / 0.991 +- 0.029.

The config_pj_auau_v4pre_z30_cent4_* configs (user, 2026-12-01) take the centrality classes 0-10, 10-20, 20-40, 40-80 %
(analysis.centrality_bins) beside the three-class ones, with the band, the vertex weights and the centrality weights (per
5 % slice) of the 30 cm set. <T_AA> is 22.862 / 14.512 / 7.1607 / 1.3744 mb^-1 (PHENIX N_coll table, the rule of the three
classes, uncertainty 10.0 / 9.8 / 9.9 / 14.1 %). config_pj_auau_v4pre_z30_cent4_nocw_floor200.yaml makes the data spectrum
and the trigger core alone, which give the vertex share 0.9447 / 0.9456 / 0.9404 / 0.9329 and the trigger efficiency
0.9760 / 0.9707 / 0.9700 / 0.9679 of the working point config_pj_auau_v4pre_z30_cent4_floor200.yaml and its _pfit and
_pfit_intime twins. The raw counts of the classes sum to those of the three classes. The relative statistical error of
the unfolded R_AA (_pfit_intime) in 40-80 % is 0.64-0.71 of the one in 50-80 % (756 against 322 tight isolated
candidates at 17-19 GeV), in 20-40 % 1.05-1.07 of the one in 20-50 %, and in 0-10 and 10-20 % 1.12-1.13 and 1.23-1.32
of the one in 0-20 %. R_AA of all classes together is 1.003 (17-19 GeV) to 1.033 (27-31 GeV) of the three-class one
with the purity fit, from the separate purity fits of 0-10 and 10-20 %.

The config_pj_auau_v4b2_z30_* configs (user, 2026-12-06) are the 30 cm ones on the 1,989 released runs of collaborator_v4
(lists/auau_data_v4b2.list with 405,526 parts, run list auau_v4b2_runs.txt) beside the 1,634 runs of the set v4pre. Derived
or measured again on the new list: the band (config_pj_auau_v4b2_z30_band.yaml, mbd_calo_band_v4b2_z30.yaml), the centrality
weights, the vertex share 0.9455 / 0.9401 / 0.9326 and the trigger efficiency 0.9738 / 0.9711 / 0.9690 (from the data
spectrum and the trigger core of _nocw_floor200). Taken over from v4pre: the vertex weights of the simulation and
xsec.minbias_efficiency 0.91. The working point is config_pj_auau_v4b2_z30_floor200.yaml with its _pfit and _pfit_intime
twins. The exposure is 1.151 of the v4pre one in every class. The unfolded R_AA over the v4pre one, averaged over 17-31 GeV
with the shared sample taken out of the error (_pfit_intime), is 0.9997 +- 0.0030 / 0.9910 +- 0.0047 / 0.9680 +- 0.0134 in
0-20 / 20-50 / 50-80 %, and the relative statistical error is 0.97 / 0.96 / 0.95 of the v4pre one.
The config_pj_auau_v4b2_z30_cent4_* configs are the same in the classes 0-10, 10-20, 20-40, 40-80 %, with the vertex share
0.9453 / 0.9460 / 0.9408 / 0.9335 and the trigger efficiency 0.9761 / 0.9700 / 0.9711 / 0.9701.
The _gap2 configs of both class sets (user, 2026-12-07) are a cross-check and not a working point. photonjet.isolation_line:
[intercept, slope, gap] classifies the isolation with a line in cent_value in place of the producer's pho_iso_class: isolated
below the line, non-isolated from the gap above it. They take the producer's line 3.2191 - 0.024593 cent_value with the gap
2.0 GeV in place of the producer's 0.8 GeV, so the regions B and D change and the regions A and C do not.

Nonfinite reconstructed vertices fail selection without aborting the file. Luminosity and
vertex/MBD correction calculations remain deferred. The Au+Au event-selection and centrality
conventions still need confirmation.

plotting/, benchmarks/, docs/, scripts/lumi_from_runs.py and metadata/luminosity/
describe the older PhotonJetTrees_v1 workflow and are not called by the current code.
