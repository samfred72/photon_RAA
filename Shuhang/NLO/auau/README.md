# NLO/auau — JETPHOX cold-nuclear expectation for the Au+Au isolated-photon R_AA

`theory_table.txt` holds the Au+Au / p+p ratios per nucleon-nucleon collision drawn by
`efficiencytool/photonjet/plotting/plot_raa_cnm_nlo.C` and `plot_theory_xsec.C`. The JETPHOX build and
card are PPG12's (`../README.md`): JETPHOX 1.3.1_4, CT18NLO, BFG II, all scales E_T, |y| < 0.7,
isolation R = 0.3 and E_T^iso < 4 GeV, direct plus one-fragmentation at NLO.

Method: one p+p run per component with "call all PDF error sets" on the helper LHAPDF set
PPG12AuRatio (`make_custom_set.py`). Each event carries its weight for every member, the member in
both beams, so the ratios are taken on the same events and their statistical error is 0.1-1 %.

- isospin = member 1 / member 0: CT18NLO averaged over the gold nucleons, (79 p + 118 n) / 197 with
  the neutron from u <-> d, over the free proton
- isospin + EPPS21 = member 3 / member 2: EPPS21nlo_CT18Anlo_Au197 (per nucleon, isospin included)
  over its baseline CT18ANLO

`nlo_trimmed.py` drops the events whose weight ratio w_k / w_0 lies outside [-5, 10] (0.002 % of the
events), the spread over the windows [0, 2] and [-20, 20] enters the error. The band is the EPPS21
90 % CL (nuclear and baseline error sets) of a LO calculation (`lo_direct.py`, `extra_checks.py`),
applied relative to its central value. The p+p scale band comes from PPG12's
`../rootFiles/jetPHOX_ct18_{05,20}_chunked.root`.

## Commands

```bash
export AUAU_JETPHOX_WORK=<work area>   # lhapdf_custom/, pawres/, the JETPHOX copies and one directory per run
cd $AUAU_JETPHOX_WORK; D=/sphenix/user/shuhangli/ppg12/NLO/auau
python3 $D/make_custom_set.py                                    # lhapdf_custom/PPG12AuRatio, 7 members
$D/setup_run.sh nlo_dir  0 0 1.0D0 16 32 1000000 51001 dir  TRUE 1000000 PPG12AuRatio TRUE
$D/setup_run.sh nlo_dir2 0 0 1.0D0 15 33 1000000 51002 dir  TRUE 1000000 PPG12AuRatio TRUE
$D/setup_run.sh nlo_onef 0 0 1.0D0 16 32 1000000 52001 onef TRUE 1000000 PPG12AuRatio TRUE
for r in nlo_dir nlo_dir2 nlo_onef; do
  singularity exec -B /sphenix/u -B /sphenix/user -B /gpfs02 /cvmfs/sphenix.sdcc.bnl.gov/singularity/rhic_sl7.sif $D/build.sh $AUAU_JETPHOX_WORK/$r
  $D/launch.sh $r
done
python3 $D/nlo_trimmed.py --dir nlo_dir,nlo_dir2 --frag nlo_onef --tag nlo_nominal   # numpy, uproot
(source /cvmfs/sft.cern.ch/lcg/views/LCG_107/x86_64-el9-gcc13-opt/setup.sh && python3 $D/extra_checks.py)   # python lhapdf
python3 $D/theory_table.py > $D/theory_table.txt
```

The runs of 2026-10-18 are in `/sphenix/user/shuhangli/claude_tmp/auau_raa_trend/isospin/jetphox`
(that layout keeps `lhapdf_custom/` one level up). `nlo_trimmed.py` and `extra_checks.py` rerun from
this directory on them give `theory_table.txt` unchanged.
