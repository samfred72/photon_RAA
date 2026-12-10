# Shuhang: Au+Au isolated-photon R_AA

Histogram makers, configs and plotting macros of the Au+Au isolated-photon R_AA (Run 25 Au+Au against the
Run 24 p+p reference), copied from the `efficiencytool/photonjet` directory of the PPG12 repository
(github.com/Shuonli/ppg12, branch PPG12-2-simplify-histogram-maker, commit 0c4894e). The directory layout of that
repository is kept so that the relative includes work unchanged.

| Path | Content |
| --- | --- |
| `efficiencytool/photonjet/` | The analysis chain. Its own `README.md` describes every macro, config key and output. |
| `efficiencytool/photonjet/histmakers/` | Event loops (`RecoEffCalculator_TTreeReader.C`, `EvtCharacter.C`, `TriggerEfficiency.C`), the cross section and R_AA (`PhotonXsec.C`), the closure (`PhotonClosure.C`), the p+p reference in the Au+Au bins (`RebinReference.C`), shared headers |
| `efficiencytool/photonjet/configs/auau/`, `configs/pp/` | One YAML per working point or variation |
| `efficiencytool/photonjet/metadata/` | Run lists, luminosity, tower mask, MBD-calorimeter bands, photon-ID models and cut lines |
| `efficiencytool/photonjet/scripts/` | Photon-ID training with tower thresholds (`floor_id.py`), luminosity per run list, variation sets |
| `efficiencytool/photonjet/plotting/` | R_AA and theory figures |
| `efficiencytool/CrossSectionWeights.h`, `efficiencytool/TruthVertexReweightLoader.h` | PPG12 headers the readers include |
| `plotting/sPhenixStyle.*`, `plotting/BlairUtils.C` | Style and helpers the plotting macros include |
| `NLO/auau/` | JETPHOX cold-nuclear expectation (isospin, EPPS21) drawn with the R_AA |
| `extra/nn_reference.C` | Writes the p+p result of the PPG12 chain under the histogram names `PhotonXsec.C` reads |

## Current working point (10 December 2026)

- Au+Au spectra of the simulation: `configs/auau/config_pj_auau_v4b2cst_z30_cent4_floor200allz.yaml` (0-10, 10-20, 20-40, 40-80 %)
  and `config_pj_auau_v4b2cst_z30_floor200allz.yaml` (0-20, 20-50, 50-80 %)
- Au+Au data spectra: `config_pj_auau_v4b2_z30_cent4_nocw_floor200allz.yaml` and `config_pj_auau_v4b2_z30_nocw_floor200allz.yaml`
- Yield, corrections and R_AA: the same names with `_pfit_intime_trig14_ppcst` (only `PhotonXsec.C` runs on them)
- p+p reference: `configs/pp/config_pj_pp_ppg12_v4cst_floor150_t80q_rbkg.yaml`

## Run

In the sPHENIX environment, from `efficiencytool/photonjet`:

~~~bash
./make_lists.sh                                                   # part lists from the tree release
./submit_photonjet.sh <config.yaml> spectrum <data|sim_signal|sim_inclusive> [parts per job]
./merge_photonjet.sh  <config.yaml> spectrum <data|sim_signal|sim_inclusive>
root -l -b -q 'histmakers/PhotonXsec.C("configs/auau/<config>_pfit_intime_trig14_ppcst.yaml")'
~~~

The p+p reference is the cross section of the PPG12 chain: `./ppg12_yield.sh <p+p config>` (it runs
`CalculatePhotonYield.C` of the PPG12 repository, which is not copied here), then `extra/nn_reference.C` and
`histmakers/RebinReference.C` for the Au+Au bins. `xsec.pp_reference` of the Au+Au config names the result.

## Notes

- The configs hold absolute paths of the inputs and outputs on the SDCC disks. Change `output.directory` and the
  input lists before running elsewhere.
- yaml-cpp is loaded from `/sphenix/u/shuhang98/install` (`histmakers/PhotonJetIO.h`, `condor/run_photonjet_job.sh`).
- `run_variations.sh` calls `plotting/calc_syst_bdt.py` of the PPG12 repository, which is not copied here.
- ROOT files, part lists and job lists are not in the repository.
