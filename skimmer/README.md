# Photon RAA skimmer for collaborator_v3

This skimmer reduces the sPHENIX RecoilJets photon–jet trees (`RJEventTreeV1`) in
`/sphenix/tg/tg01/bulk/jbennett/thesisAna/recoiljets/collaborator_v3/` to the content needed for the
inclusive isolated-photon R_AA in Au+Au, with the p+p reference. The release README has the
production details (calibrations, embedded centrality, run lists).

## Locations (SDCC)

| What | Where |
|---|---|
| code (copy of this folder) | `/sphenix/user/samfred/projects/photon_raa/skimmer` |
| skimmed trees | `/sphenix/tg/tg01/jets/samfred/photon_raa/skim_v3/<lane>/<group>/skim_<tag>.root` |
| job lists | `/sphenix/tg/tg01/jets/samfred/photon_raa/joblists/` |
| logs | `/sphenix/tg/tg01/jets/samfred/photon_raa/logs/<lane>/` |
| nominal run exclusions | `skim_v3/nominal_analysis_exclusions.json` (copied from the release manifest) |

The lanes are: `auau_data`, `auau_photon_embedded` (Photon12, Photon20), `auau_inclusive_embedded` (Jet12–40),
`pp_data`, `pp_photon_sim`, `pp_photon_di`, `pp_inclusive_sim`, `pp_inclusive_di`.
For DATA there is one file per run. For simulation there is one file per 200 input parts (200k events).

## Output file contents

### `photonTree`
This tree holds the full events, with 430 of the 1,366 input branches. An event is kept if it has a
reconstructed photon (`n_pho_et>0`), a UE-subtracted photon (`n_phosub_et>0`), or a truth photon with
pT ≥ 5 GeV. Events are never split, so every cross-index stays valid: `pho_assoc_truthpho` →
`truthpho`, `plink_reco`/`plink_truth`, `isow_*`/`uev2iso_*` (per photon × R = 0.3, 0.4), and
`phosubiso_parent` → `phosub`. Every array keeps its `n_<branch>` counter.

The kept groups are listed in `branches_photonTree.txt`:
- **Event:** `evt_*` (identity, `evt_record`, `evt_reject_reason`, `evt_terminal_status`), centrality and
  minimum bias (`cent_value`, `cent_native_bin`, `cent_mb_decision`, `cent_mb_bunch_class`, …), vertex,
  MBD sums and times, `trig_scaled`/`trig_live`, weights (`w_*`, `ppg12_*`), calorimeter sums, and UE flow
  (`ue_v2`, `ue_psi2`, `uevar_*`).
- **Photons:** kinematics, shower shapes, the producer and nominal BDT (`pho_prodbdt_*`, `pho_bdt_score`),
  the frozen classes `pho_id_class` (3 tight, 1 non-tight, 2 excluded, 0 below, -1 not scored) and
  `pho_iso_class` (2 isolated, 0 non-isolated, 1 excluded, -1 invalid), NPB score and pass, timing, truth
  match, and `recopho_*`.
- **Isolation:** `isow_*` (cone sum, threshold and pass for each photon × radius) and `uev2iso_*`.
- **UE systematics:** `phosub_*`, `phosubiso_*`, `phosubv2iso_*` and `phosubshapes_*`.
- **Truth:** `truthpho_*`, `plink_*`, `truthmiss_*`, `truthcen_*`, `truthvtx_*` and `embdiag_*` (stitching).

The skim drops jets, isolation-cone constituents (`isoc_*`), cells, MBD per-PMT arrays, per-tower UE,
production diagnostics, the 25 NPB input features, the BDT input vector, and the alternative shower views
(`shv_*`). To restore any of them, edit `branches_photonTree.txt` and rerun.

### `exposure`
The exposure tree has one row per input event, including the minimum-bias-rejected exposure rows
(`evt_record==1`). Use it for N_evt. Its branches are `run`, `evt_record`, `evt_reject_reason`,
`evt_terminal_status`, `evt_embedded_mb_decision`, `cent_mb_decision`, `cent_mb_bunch_class`,
`cent_inputs_valid`, `vtx_valid`, `cent_value`, `vtx_z`, `truth_vtx_z`, `w_event`, `trig_scaled`,
`trig_live`, `n_pho` and `n_phosub`. `vtx_z` and `truth_vtx_z` are rounded to a relative precision of
about 2e-4 (0.015 cm at 60 cm).

### `scalers`
This tree has one row per input part file. It holds the minimum and maximum of the cumulative GL1
`raw`, `live` and `scaled` scalers (64 bits each), plus the minimum and maximum `gl1_bco`, over events
with `gl1_bco>0`. For a run, the counts are max over its files minus min over its files.

### `hists/`
- `hCentVtx_MB`: cent × vtx for `evt_record==0 && cent_mb_decision==1`.
- `hCentVtx_all`: the same with no selection.
- `hEvtRecordReject`: event counts by record and reject reason.
- `hEvtTerminalStatus`: event counts by terminal status.
- `hSumW`: the sum of `w_event`.

### `meta/`
This folder holds the small meta strings from the first input file: definitions and codes, trigger
names and prescales, conditions, centrality binding, and photon-ID and isolation receipts. It also holds
`skim_inputs` (the input file list) and `skim_info` (counts and the selection).

## Notes for the analysis

- **Au+Au DATA.** Only minimum-bias events are reconstructed. The MB-rejected rows survive only in
  `exposure`. A typical event selection is `evt_record==0 && cent_mb_decision==1 && vtx_valid==1`
  plus a vertex cut.
- **Au+Au MB sample is incomplete in most runs.** In about 2,300 of 2,446 runs the trees hold only about 5% of the
  events the GL1 scaled MB counter recorded, and that subset is central-heavy (about 58% in 0–10%). The
  145 runs in `qa/unbiased_runs.txt` hold 45–55% and are close to flat. The input DST_JETCALO segments already
  carry this; the skim keeps every input event. Use only unbiased runs for MB normalization until this is resolved.
- **Centrality convention.** `cent_value` is the official bin b = 1…N covering percentile [b−1, b); 0 is invalid.
- **Run exclusions.** Apply the exclusions in `nominal_analysis_exclusions.json` (MBD-problem runs) at
  analysis time. The skim keeps those runs.
- **Embedded centrality.** In embedded simulation, `cent_value` is already recomputed with the DATA gain
  calibration (see the release README).
- **Weights.** Simulation weights are in `w_event` (also `w_xsec`, `w_slice` and `w_sidi`). Stitching
  denominators count every event, so take them from `exposure` or `hists/hSumW`, not from `photonTree`.
- **Triggers.** The photon-trigger bit numbers change between runs. Use `meta/trigger_selection` and
  `meta/trigger_run_info` in each run file.

## Running

```bash
# on sphnxuser01, with the sPHENIX environment
source /opt/sphenix/core/bin/sphenix_setup.sh -n new
cd /sphenix/user/samfred/projects/photon_raa/skimmer
./build.sh                                                            # skim_photon_raa, make_joblists, check_jobs
W=/sphenix/tg/tg01/jets/samfred/photon_raa
./make_joblists --workdir $W --outdir $W/skim_v3            # all lanes
condor_submit skim.sub JOBS=$W/joblists/jobs_auau_data.txt           # one lane at a time
./check_jobs $W/joblists/jobs_auau_data.txt --resubmit $W/joblists/resub_auau_data.txt [--deep]
```

To test one file list locally, run `./run_skim.sh $PWD <lane> <group> <tag> <list> <out.root>`.
The `--groups` and `--max-files` options of `make_joblists` build small test lists. `check_jobs --deep` opens each output and checks that the
`exposure` entries equal `input_entries` in `meta/skim_info`. All tools are C++ (ROOT and nlohmann json), built
with the gcc-14 toolchain, so source the sPHENIX setup before running them.

## skim_keep: the keep.txt skim

`skim_keep.cc` writes only the values listed in `keep.txt` (tree `skimTree`). An event is kept if it is
reconstructed (`evt_record == 0`) and has a reco cluster with pT > 10 GeV or, in simulation, a truth photon with
pT > 10 GeV (`--min-pt` changes the threshold); all clusters and truth photons of a kept event are written.
Beyond `keep.txt` it also writes `cent_mb_decision`, `cluster_iso04` (R = 0.4) and `cluster_iabcd` (0 A, 1 B,
2 C, 3 D, -1 none), for simulation `w_event` and `w_active` (the PPG12 event weight and whether it applies;
an event with `w_active == 0` gets weight 0 when samples are combined, see `macros/add_MC_hists.C`), and for DATA the per-file GL1 `scalers` tree over all input events, in the same layout as
`skim_photon_raa` (so `qa/pp_lumi.C` reads it), and the normalization event counts `hevents_good`,
`hevents_mb` and `hevents_ph` (centrality percentile x |v_z| TH2Ds filled from every event before the pT
selection, in the same layout as the hevents_* of `src/slimmer`; the MB and photon bits used are in
`meta/skim_info`); the header of `skim_keep.cc` maps every output branch to its RJEventTreeV1 source. Data or
simulation is read from `meta/source`. The trigger vectors are `Bool_t[64]`; the bit names are in
`meta/trigger_selection` of each output (they change between runs). `hEvents` and `meta/skim_info` hold the
event counts. It uses the same job lines as `skim_photon_raa`, so `make_joblists` and `check_jobs` (without
`--deep`, which looks for the old `exposure` tree) work unchanged. Use its own work directory so the existing
job lists are not overwritten:

```bash
# only trees on tg: skims and merged trees go to T, job lists and logs to K (in this project)
T=/sphenix/tg/tg01/jets/samfred/photon_raa/keep
K=/sphenix/user/samfred/projects/photon_raa/skimmer/keep_work
./make_joblists --workdir $K --outdir $T/skims
mkdir -p $K/logs/{auau_data,auau_photon_embedded,auau_inclusive_embedded,pp_data,pp_photon_sim,pp_photon_di,pp_inclusive_sim,pp_inclusive_di}
condor_submit skim_keep.sub JOBS=$K/joblists/jobs_auau_data.txt     # one lane at a time
./check_jobs $K/joblists/jobs_auau_data.txt --resubmit $K/joblists/resub_auau_data.txt
# merge: one file per lane and one per simulation sample into $T/hadded (lists and logs in $K/hadd)
cd $K/hadd && setsid nohup ./hadd_lanes.sh > hadd_lanes.out 2>&1 < /dev/null &
cd $K/hadd && setsid nohup ./hadd_samples.sh > hadd_samples.out 2>&1 < /dev/null &
```

Size: in the tests about 0.02% of Au+Au DATA events, 0.15% of p+p DATA events and 85-99% of simulation events
pass, at 80-500 bytes per kept event. A data file also carries ~60 kB of scalers and event-count histograms.
