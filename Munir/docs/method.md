# Method

Reco E<sub>T</sub> bins: 15, 17, 19, 21, 23, 25, 27, 31, 34 GeV; truth bins of the unfolding: 0, 13, 15, …, 31, 34, 1000 GeV.
Reported bins: 17–31 GeV. Both systems use these bins (`common/Binning.h`).
Centrality: `cent_value − 0.5`, classes of `common/CentClasses.h`.

## Event selection (data)

- not rejected before reconstruction (`evt_reject_reason != 1`, where the branch exists);
- scaled trigger bit 23 (Photon 12 GeV + MBD N&S ≥ 2);
- minimum-bias decision (`cent_mb_decision == 1`);
- finite |z<sub>vtx</sub>| ≤ 10 cm;
- centrality in 0–80 %;
- inside the MBD-calorimeter core band: E<sub>calo</sub> within mean ± 3.5σ at the MBD charge Q, mean and σ cubic in Q/1000
  (`common/MbdCaloBand.h`).

## Photon selection

- |η| < 0.7, centre tower of the H0 shower view not in the tower mask (`common/TowerMask.h`);
- common cuts: `pho_npb_score > 0.5`, 0.6 < et1 < 1, e11/e33 < 0.98, 0.8 < e32/e35 < 1;
- tight: `pho_id_class == 3`; non-tight: `pho_id_class == 1`;
- isolated: `pho_iso_class == 2`; non-isolated: `pho_iso_class == 0`.

| | isolated | non-isolated |
|---|---|---|
| **tight** | A | B |
| **non-tight** | C | D |

The working-point variants (`common/WpVariants.h`) take the ID and the isolation from the BDT score and the R = 0.3 cone
sum with lines in centrality instead of the stored classes: REF (bdt70, isolation80), T60, T80 (tight line), I70, I90
(isolation line).

## Simulation (step 7 fill)

- events owned by the generator-filter photon (sample stitching 12–20 and ≥ 20 GeV, `common/SimSamples.h`);
- weight = sample weight × centrality weight of the 5 % slice;
- fiducial truth photon: |η| < 0.7, truth isolation (R = 0.3) < 4 GeV, prompt;
- match: `pho_assoc_state == 2` → `pho_assoc_truthpho`;
- efficiency stages: selected → reconstructed → isolated → identified (region A);
- the denominator also counts events that fail only the MBD-calo band.

Centrality weights: w(c<sub>i</sub>) = p<sub>data</sub>(c<sub>i</sub>) / p<sub>sim</sub>(c<sub>i</sub>) in 16 slices of 5 %,
each p the centrality distribution of events with a leading tight isolated candidate (15–35 GeV), normalised over 0–80 %.

Response smearing: reco = E<sub>T</sub> + σ<sub>extra</sub>(p<sub>T</sub>) p<sub>T</sub> g, with
σ<sub>extra</sub>² = σ<sub>data</sub>² − σ<sub>MC</sub>², σ² = p0²/p<sub>T</sub> + p1²/p<sub>T</sub>² + p2²,
data (0.15, 0.05, 0.05), MC (0.185, 0, 0.04); g is one standard normal per stored photon from a generator seeded by the
part file, so the smearing is reproducible.

## Step 6 — prompt yield and purity

Signal leakage from the simulation: f<sub>X</sub> = S<sub>X</sub> / S<sub>A</sub>, X = B, C, D, with their simulation errors.

In each E<sub>T</sub> bin the four counts are fitted with a Poisson likelihood (`common/AbcdFit.h`):

| Region | Expected count |
|---|---|
| A (tight, isolated) | S + b |
| B (tight, non-isolated) | f<sub>B</sub> S + b x |
| C (non-tight, isolated) | f<sub>C</sub> S + b y |
| D (non-tight, non-isolated) | f<sub>D</sub> S + b x y R |

with S, b, x, y ≥ 0 and R = R<sub>bkg</sub> = 1 (the background's isolation independent of its ID). The leakages are free
parameters with Gaussian constraints from their simulation errors, so their uncertainty is part of the error of S.
Weighted counts enter as effective counts (n/σ)².

- **Central value.** Four counts and four free parameters: when the solution is physical the fit reproduces the counts
  exactly, and S is the root of (f<sub>D</sub> − R f<sub>B</sub> f<sub>C</sub>) S² − (A f<sub>D</sub> + D − R B f<sub>C</sub> − R C f<sub>B</sub>) S + (A D − R B C) = 0.
  Without leakage it reduces to S = A − B C / D.
- **Physical limits.** Because b ≥ 0, the purity S / A cannot exceed 1: an unphysical solution stops at the boundary.
- **Errors.** MINOS interval at Δ(−ln L) = 0.5, asymmetric (`h_prompt_errlo`, `h_prompt_errhi`); `h_prompt` carries
  their mean. These errors include all four regions and the leakages, not only the Poisson error of A.
- **Purity.** P = S / A per bin (`h_purity`). The nominal yield is the per-bin S.
- **Smoothing (cross-check).** P(E<sub>T</sub>) = 1 − c e<sup>−d E<sub>T</sub></sup> fitted to the per-bin purities
  (`h_purity_smooth`); with `ISO_PURITY_SMOOTH 1` the yield is S = A · min(P<sub>smooth</sub>, 1). The difference
  between the two is a systematic uncertainty of the purity.

Option `STEP6_LEAKSCALE`: f<sub>C</sub> and f<sub>D</sub> scaled per class (data-driven leakage correction).

## Step 7 — unfolding

RooUnfoldBayes (2 iterations) of S with the response of the step 7 fill (`common/Unfold.h`; the p+p reference is
unfolded by the same code).
Efficiency ε = (truth photons with a region-A reco match in range) / (fiducial truth photons), in the reported truth bins.

## Steps 3, 4 — normalisation inputs

- exposure: per part, the live count of the minimum-bias bit 14 over the part, divided by the bit-23 prescale;
- N<sub>evt</sub> = exposure / σ<sub>MB</sub> × σ<sub>inel</sub> × class width × vertex fraction, σ<sub>MB</sub> = 6.324 b, σ<sub>inel</sub> = 6.825 b;
- vertex fraction: events with |z| ≤ 10 cm / events with |z| < 60 cm, per class;
- trigger efficiency: Σ<sub>runs</sub> w · fired / Σ<sub>runs</sub> w · all for tight isolated candidates at 16–32 GeV,
  w = exposure / scaled count of the reference bit (bit 12), per class.

## Step 8 — yields and R<sub>AA</sub>

- bin-by-bin: Y = S · corr / (N<sub>evt</sub> ΔE<sub>T</sub> ε<sub>trig</sub>), corr = fiducial truth photons / tight isolated signal candidates;
- unfolded: Y = U / (ε N<sub>evt</sub> Δp<sub>T</sub> ε<sub>trig</sub>);
- R<sub>AA</sub> = Y / (⟨T<sub>AA</sub>⟩ σ<sub>pp</sub>), with the p+p cross section in the same bins;
- R<sub>CP</sub> = (Y / ⟨T<sub>AA</sub>⟩)<sub>class</sub> / (Y / ⟨T<sub>AA</sub>⟩)<sub>last class</sub>;
- the ⟨T<sub>AA</sub>⟩ uncertainty is a normalisation box at 1, not part of the point errors.

Option `STEP8_IDSF`: the efficiency scaled per class by the tight-ID data/simulation factor.

## p+p reference (pp/)

ABCD counts in p+p data (trigger bit 30, |z| ≤ 60 cm, BDT and shower-shape tight / non-tight windows, R = 0.4 isolation),
the photon-jet simulation (isolation of the simulation corrected as iso × a + b, `ISO_PP_ISO_SCALE`, `ISO_PP_ISO_SHIFT`),
the cross section with the same likelihood yield and unfolding as Au+Au (luminosity 64.3718 pb⁻¹). Everything is done
directly in the Au+Au bins (`common/Binning.h`: reco 15–34 GeV, truth 0, 13, 15, …, 34, 1000 GeV), so the reference
needs no rebinning and R<sub>AA</sub> divides like by like.
