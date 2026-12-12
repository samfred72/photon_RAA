# Changelog

## 2026-12-10 — repository

- Macros organised by role: `data/`, `sim/`, `analysis/`, `calib/`, `pp/`; shared code in `common/`.
- One configuration file (`config/analysis.csh`), frozen per pass; three stages (`run/stage1_data.csh`,
  `run/stage2_sim.csh`, `run/stage3_chain.csh`); one job script (`run/job.csh`) for every Condor job.
- The MBD-calo band, metadata JSON and tower-mask readers, previously copied in five or six macros, moved to
  `common/MbdCaloBand.h`, `common/MetaJson.h` and `common/TowerMask.h` (identical code).
- `step5_sim.C` retired: the step 7 fill writes the same histograms, which steps 6–8 read.
- The folder of the p+p truth-vertex reweighting files is a configuration setting (`ISO_PP_VTXW_DIR`).
- `run/validate.csh` and `tools/compare_outputs.C`: bin-by-bin comparison with an earlier pass.
- `plots/plot_raa.C`: R_AA and R_CP of a pass.
- Step 6 and the p+p step 3: the prompt yield from a Poisson likelihood fit of the four ABCD regions per bin (`common/AbcdFit.h`),
  MINOS errors, leakages as constrained parameters; the Padé smoothing and the toy errors removed; smoothing
  1 − c exp(−d E_T) as an option (`ISO_PURITY_SMOOTH`).
- The p+p chain runs in the Au+Au bins (`common/Binning.h`, one place for the edges of both systems); `pp_rebin.C`
  removed: the reference no longer needs rebinning.
- `common/Unfold.h`: one unfolding code for the Au+Au step 7 and the p+p cross section; the p+p step 3 rewritten
  around it and the shared ABCD helpers (raw purity, R_bkg per bin); the step 8 ratio rewritten.
- Renamed: `step8_xsec.C` → `analysis/step8_raa.C` (yields, R_AA, R_CP), `pp_step3_xsec.C` → `pp/pp_step3_cross_section.C`.

## Before the repository (development area, November–December 2026)

- Version 4 trees and the version 4 embedded simulation; tower mask, MBD-calo band and centrality weights re-derived
  for version 4 (`calib/v4/`).
- Two centrality schemes in one pass: A (0–20, 20–50, 50–80 %) and B (0–10, 10–20, 20–40, 40–80 %); R_CP against the
  scheme's last class; ⟨T_AA⟩ and its uncertainty per scheme.
- Working-point variants REF, T60, T80, I70, I90 of the photon ID and isolation, run through steps 6–8.
- Optional data-driven photon-ID correction: tight-ID scale factor in step 8 (`STEP8_IDSF`) and leakage scale in
  step 6 (`STEP6_LEAKSCALE`).
- p+p reference: simulation isolation correction as two arguments; optional R_bkg per bin; rebinning into the Au+Au bins.
- Step 3 exposure: rows with a zero live counter are not readings. Step 4: the "accepted" level is acceptance and mask
  only.
