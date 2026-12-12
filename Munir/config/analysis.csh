# config/analysis.csh — every path and choice of one analysis pass, in one place.
# The run/ scripts source it; stage 1 freezes a copy in output/<tag>/config.csh, and every later stage and every Condor
# job of that pass reads the frozen copy, so editing this file never changes a pass that is already running.
# Paths without a leading / are relative to ISO_TOP.

# ---- the pass
setenv ISO_TAG       v4                         # name of the pass: outputs in output/$ISO_TAG (never overwritten)
setenv ISO_TOP       /gpfs/mnt/gpfs02/sphenix/user/mdaradkeh1/isoPhotonAuAu_gh   # this repository (not the development area)
setenv ISO_SETUP     /cvmfs/sphenix.sdcc.bnl.gov/alma9.2-gcc-14.2.0/opt/sphenix/core/bin/sphenix_setup.csh
setenv ISO_MAXJOBS   9999                       # largest Condor submission

# ---- Au+Au data
setenv ISO_DATA      /sphenix/tg/tg01/bulk/jbennett/thesisAna/recoiljets/collaborator_v4/auau_data
setenv ISO_RUNMIN    66000
setenv ISO_RUNMAX    80000
setenv ISO_EXCLUDED  "68531 68532 68533 69145 69146 69148 69149 69150 69151 69152 69153 69197 69198 69201 69202 69203 71627 71651 71698 76196 76234 76528 76597 76662 77144 77424"
setenv ISO_RUNLIST   ""                         # a fixed run list (one run per line) instead of scanning ISO_DATA

# ---- Au+Au embedded photon simulation
setenv ISO_SIM       /sphenix/tg/tg01/bulk/jbennett/thesisAna/recoiljets/collaborator_v4/auau_sim
setenv ISO_SIM_SAMPLES "PhotonJet12 PhotonJet20"   # sample folders; files: <sample>/CURRENT/part-*.root
setenv ISO_SIM_CHUNK 50                         # files per simulation job

# ---- calibration inputs
setenv ISO_MASK      calib/v4/tower_mask.txt    # tower mask (calib/mask_fill.C, calib/mask_derive.C)
setenv ISO_BAND      calib/v4/mbdcalo_band.yaml # MBD-calo band (calib/mbdcalo_fill.C, calib/mbdcalo_derive.C); "" = frozen
setenv ISO_CW        derive                     # centrality weights: "derive" (stage 2) or a file such as calib/v4/cw.txt

# ---- selection options
setenv ISO_VARIANTS  1                          # 1: also the working-point variants REF T60 T80 I70 I90
setenv ISO_SMEAR     1                          # 1: response smearing (nominal), 0: none
setenv ISO_PURITY_SMOOTH 0                      # 0: per-bin prompt yield (nominal), 1: smoothed purity 1 - c exp(-d E_T)

# ---- step 8
setenv ISO_PP_REF    output/pp_v3_aubins/xsec_pp.root   # p+p reference cross section (run/pp_reference.csh), in the Au+Au bins
setenv ISO_TAA_A     ""                         # <T_AA> [mb^-1] scheme A, "" = PHENIX default of step8_raa.C
setenv ISO_DTAA_A    ""
setenv ISO_TAA_B     "22.75,14.54,7.23,1.34"    # scheme B (0-10/10-20/20-40/40-80 %): sPHENIX Glauber (Sam)
setenv ISO_DTAA_B    "1.53,1.26,0.98,0.37"

# ---- optional data-driven photon-ID correction (7 numbers, one per class index of common/CentClasses.h); "" = off
setenv ISO_IDSF      ""                         # tight-ID efficiency scale factor, step 8
setenv ISO_LEAKSCALE ""                         # signal-leakage scale for f_C and f_D, step 6

# ---- p+p reference (run/pp_reference.csh)
setenv ISO_PP_TAG    pp_v3_aubins
setenv ISO_PP_DATA   /sphenix/tg/tg01/bulk/jbennett/thesisAna/recoiljets/collaborator_v3/pp_data
setenv ISO_PP_SIM    /sphenix/tg/tg01/bulk/jbennett/thesisAna/recoiljets/collaborator_v3/pp_sim
setenv ISO_PP_CHUNK  200
setenv ISO_PP_VTXW_DIR /sphenix/user/shuhangli/ppg12/efficiencytool/truth_vertex_reweight/output   # truth-vertex reweighting (0mrad/, 1p5mrad/)
setenv ISO_PP_ISO_SCALE 1.0                     # simulation isolation correction iso x a + b
setenv ISO_PP_ISO_SHIFT 0.1
