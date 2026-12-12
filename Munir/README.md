# isoPhotonAuAu

Isolated prompt-photon production in Au+Au collisions at √s<sub>NN</sub> = 200 GeV with sPHENIX:
per-event yields, the nuclear modification factor **R<sub>AA</sub>** and **R<sub>CP</sub>** in two centrality schemes,
from the collaborator photon trees (version 4) and the embedded photon-jet simulation.

The chain is ROOT macros driven by three tcsh stages on the SDCC cluster. Every choice of a pass lives in one file,
`config/analysis.csh`. A pass never overwrites another, and `run/validate.csh` proves the numbers bin by bin against
an earlier pass.

## The chain

```mermaid
flowchart LR
  subgraph S1["stage 1 — Condor, one job per run / list"]
    D1["step 1<br/>ABCD counts"]
    D3["step 3<br/>exposure, vertex"]
    D4["step 4<br/>trigger efficiency"]
    CW["centrality-weight<br/>inputs (data, sim)"]
  end
  subgraph S2["stage 2"]
    W["centrality weights"]
    IN["vertex fractions,<br/>trigger efficiencies"]
    D7["step 7 fill (Condor)<br/>efficiency, leakage, response"]
  end
  subgraph S3["stage 3"]
    P6["step 6<br/>ABCD likelihood fit<br/>(yield, purity)"]
    U7["step 7<br/>Bayesian unfolding"]
    X8["step 8<br/>yields, R_AA, R_CP"]
  end
  PP["p+p reference<br/>run/pp_reference.csh"]
  CW --> W --> D7
  D3 --> IN
  D4 --> IN
  D1 --> P6
  D7 --> P6 --> U7 --> X8
  D7 --> U7
  IN --> X8
  D3 --> X8
  PP --> X8
```

| Step | Macro | What it gives |
|---|---|---|
| 1 | `data/step1_raw_counts.C` | tight/non-tight × isolated/non-isolated counts (regions A, B, C, D) per class and E<sub>T</sub> bin |
| 3 | `data/step3_fill.C` | minimum-bias exposure of the photon trigger, vertex distribution per class |
| 4 | `data/step4_fill.C` | photon-trigger efficiency inputs against minimum-bias reference triggers |
| — | `calib/cw_fill.C`, `calib/cw_derive.C` | centrality weights of the simulation (data / simulation in 5 % slices) |
| 7 fill | `sim/step7_fill.C` | reconstruction, isolation and ID efficiencies; signal leakage into B, C, D; unfolding response |
| 6 | `analysis/step6_purity.C` | prompt yield and purity per bin: Poisson likelihood fit of the four ABCD regions with signal leakage |
| 7 unfold | `analysis/step7_unfold.C` | Bayesian unfolding (RooUnfold, 2 iterations) and its efficiency, with `common/Unfold.h`, the same code as the p+p reference |
| 8 | `analysis/step8_raa.C` | normalisation, per-event yields, R<sub>AA</sub>, R<sub>CP</sub>, ⟨T<sub>AA</sub>⟩ uncertainty |

The formulas of each step are in [`docs/method.md`](docs/method.md).

## Layout

```
config/     analysis.csh — every path and option of a pass
common/     shared headers: bins, centrality classes, ABCD likelihood fit, unfolding, simulation samples, working-point
            variants, MBD-calo band, tower mask, metadata JSON, plot style
calib/      derivation of the tower mask, MBD-calo band and centrality weights; calib/v4/ holds the version 4 files
data/       steps 1, 3, 4 on Au+Au data, their summaries, the step 8 inputs per scheme
sim/        step 7 fill on the embedded photon simulation
analysis/   steps 6, 7 (unfolding), 8, and the working-point extraction
pp/         the p+p reference cross section (data counts, simulation, cross section), in the Au+Au bins
plots/      plot_raa.C — R_AA and R_CP of a pass
tools/      compare_outputs.C — two ROOT files compared histogram by histogram
run/        job.csh, submit.csh, make_lists.csh, stage1_data.csh, stage2_sim.csh, stage3_chain.csh,
            pp_reference.csh, validate.csh
docs/       method.md, validation.md, CHANGELOG.md
external/   place for the producer's MbdCaloCoreCut.h (only for re-deriving the band)
```

## Running a pass

From the repository on the cluster (tcsh), in its own folder (not the development area), after setting `ISO_TOP` and
`ISO_TAG` in `config/analysis.csh`:

The p+p reference is made once, before stage 3:

```tcsh
tcsh run/pp_reference.csh submit   # p+p data and simulation jobs
tcsh run/pp_reference.csh finish   # when condor_q is empty: output/<ISO_PP_TAG>/xsec_pp.root
```

Then the Au+Au pass:

```tcsh
tcsh run/stage1_data.csh          # freezes the config, checks the macros, makes the lists, submits the data jobs
# ... when condor_q is empty
tcsh run/stage2_sim.csh v4        # merges, centrality weights, step 8 inputs, submits step 7
# ... when condor_q is empty
tcsh run/stage3_chain.csh v4      # steps 6, 7, 8 for the nominal and the variants, plots, summary
```

Everything of the pass is in `output/<tag>/`:

| Path | Content |
|---|---|
| `config.csh` | the frozen configuration of the pass (every job reads this copy) |
| `lists/` | run list, per-run file lists, simulation lists, Condor queues |
| `step1/ step3/ step4/ cw_data/ cw_sim/ step7/` | one ROOT file and log per job |
| `merged/` | merged step 1, 3, 7 and centrality-weight inputs |
| `calib/cw.txt` | the centrality weights of the pass |
| `chain/<variant>/` | `step6.root`, `unfold.root`, `step8_A.root`, `step8_B.root` and their logs (NOM, REF, T60, T80, I70, I90) |
| `plots/` | `NOM_A_raa.png`, `NOM_B_raa.png`, `NOM_*_rcp.png` |
| `summary/` | `stage1.txt`, `stage2.txt`, `chain.txt`, the step 8 inputs |

Rules built into the scripts:
- a stage stops if its outputs exist; nothing is overwritten;
- a stage stops before merging if a job's file is missing;
- every Condor submission is checked to stay under `ISO_MAXJOBS` (9999);
- every job reads the configuration frozen at stage 1, so editing `config/analysis.csh` never changes a running pass.

A single job runs by hand for a test:

```tcsh
tcsh run/job.csh output/v4/config.csh step1 output/v4/lists/data/74001.list /tmp/test_step1
```

## Centrality schemes

| Scheme | Classes | Class indices | ⟨T<sub>AA</sub>⟩ default |
|---|---|---|---|
| B (nominal) | 0–10, 10–20, 20–40, 40–80 % | 3, 4, 5, 6 | sPHENIX Glauber, set in the config |
| A | 0–20, 20–50, 50–80 % | 0, 1, 2 | PHENIX, arXiv:1208.2254 |

Every fill macro books all seven classes in one pass; R<sub>CP</sub> is taken against the last class of the scheme.

## Options

| Setting | Effect |
|---|---|
| `ISO_VARIANTS 1` | the working-point variations REF, T60, T80, I70, I90 of the ID and isolation, run through steps 6–8 |
| `ISO_CW derive` or a file | derive the centrality weights in stage 2, or use a fixed file |
| `ISO_SMEAR 0` | no extra energy smearing in the response |
| `ISO_PURITY_SMOOTH 1` | yield from the smoothed purity 1 − c e<sup>−d E<sub>T</sub></sup> instead of the per-bin fit (systematic check) |
| `ISO_IDSF`, `ISO_LEAKSCALE` | data-driven photon-ID correction: tight-ID scale factor (step 8) and leakage scale (step 6), one number per class index |
| `ISO_PP_REF` | the p+p reference; `run/pp_reference.csh submit` then `finish` makes it, in the Au+Au bins (no rebinning) |

## Validation

```tcsh
tcsh run/validate.csh /gpfs/mnt/gpfs02/sphenix/user/mdaradkeh1/isoPhotonAuAu v4all 2
```

reruns the fill macros on two runs and one simulation list (compared histogram by histogram) and step 6 on the earlier
pass's merged files (per-bin purity, leakages and correction compared). The verdict is the last line of `output/validate_v4all/validate.txt`. See
[`docs/validation.md`](docs/validation.md).

## Requirements

- sPHENIX software environment (`ISO_SETUP`), ROOT 6 with RooUnfold (`libRooUnfold`);
- HTCondor for stages 1 and 2;
- read access to the collaborator trees (paths in the config).
