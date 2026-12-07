#!/bin/bash
# Build DAG/histmaker.dag:
#   - one histmaker.C job per merged skim in keep/hadded (per-lane and per-sample files);
#   - for each weighted simulation lane (p+p and auau_photon_embedded), one add_MC_hists.C job that runs after all of that lane's per-sample
#     histmaker jobs and writes hists/<lane>_weighted_hists.root;
#   - one puritymaker.C job per species (hists/purity_<species>.root) after its data histmaker job and its MC
#     leakage input: pp after pp_data and add_pp_photon_sim, auau after auau_data and add_auau_photon_embedded;
#   - one make_spectra.C job per species (hists/spectra_<species>.root) after its data histmaker job;
#   - one make_norm.C job per species (hists/norm_<species>.root: Au+Au N_evt per centrality class, p+p luminosity),
#     with no parent (it reads the per-run skims directly);
#   - trigger_corr.C per species (hists/trigcorr_<species>.root), glauber_taa.C (hists/taa_auau.root), and
#     vtx_eff_pp.C (hists/vtxeff_pp.root, after norm_pp), pp_bkg_npbfit.C (hists/ppbkg_pp.root), and
#     compute_raa.C (hists/raa.root) after all of its inputs. Drawing is separate: drawing/draw.sh.
# Usage (on an SDCC user node):
#   ./make_histmaker_dag.sh
#   ./submit_histmaker_dag.sh     (submits from /tmp: SDCC requires condor logs in /tmp)
# Histograms go to photon_raa/hists; job logs and DAGMan's log to DAG/ (nothing but trees on tg).
set -e
DAGDIR=/sphenix/user/samfred/projects/photon_raa/DAG
HADDED=/sphenix/tg/tg01/jets/samfred/photon_raa/keep/hadded
MC_LANES="pp_photon_sim pp_photon_di pp_inclusive_sim pp_inclusive_di auau_photon_embedded"
mkdir -p $DAGDIR/logs
dag=$DAGDIR/histmaker.dag
echo "CONFIG $DAGDIR/dagman.config" > $dag
n=0
for f in $(find $HADDED -name "*.root" ! -name "*hists.root" | sort); do
  rel=${f#$HADDED/}; tag=${rel%.root}; tag=${tag//\//__}   # pp_photon_sim/run28_photonjet10 -> pp_photon_sim__run28_photonjet10
  echo "JOB $tag $DAGDIR/histmaker.sub" >> $dag
  echo "VARS $tag infile=\"$f\" tag=\"$tag\"" >> $dag
  echo "RETRY $tag 2" >> $dag
  n=$((n + 1))
done
names=$(find $HADDED -name "*.root" ! -name "*hists.root" -exec basename {} \; | sort | uniq -d)
if [ -n "$names" ]; then echo "ERROR: these file names occur twice and would overwrite each other in hists/: $names"; exit 1; fi
na=0
for l in $MC_LANES; do
  parents=$(find $HADDED/$l -maxdepth 1 -name "*.root" 2>/dev/null | sort | while read f; do b=$(basename $f .root); echo -n "${l}__$b "; done)
  if [ -z "$parents" ]; then echo "WARNING: no per-sample files for $l; no add_MC_hists job"; continue; fi
  echo "JOB add_$l $DAGDIR/add_MC_hists.sub" >> $dag
  echo "VARS add_$l lane=\"$l\" tag=\"add_$l\"" >> $dag
  echo "RETRY add_$l 1" >> $dag
  echo "PARENT $parents CHILD add_$l" >> $dag
  na=$((na + 1))
done
np=0
for sp in pp auau; do
  if [ $sp = pp ]; then parents="pp_data add_pp_photon_sim"; else parents="auau_data add_auau_photon_embedded"; fi
  missing=""
  for par in $parents; do grep -q "^JOB $par " $dag || missing="$missing $par"; done
  if [ -n "$missing" ]; then echo "WARNING: no DAG node(s)$missing; no puritymaker job for $sp"; continue; fi
  echo "JOB purity_$sp $DAGDIR/puritymaker.sub" >> $dag
  echo "VARS purity_$sp species=\"$sp\" tag=\"purity_$sp\"" >> $dag
  echo "RETRY purity_$sp 1" >> $dag
  echo "PARENT $parents CHILD purity_$sp" >> $dag
  np=$((np + 1))
done
ns=0
for sp in pp auau; do
  if ! grep -q "^JOB ${sp}_data " $dag; then echo "WARNING: no DAG node ${sp}_data; no make_spectra job for $sp"; continue; fi
  echo "JOB spectra_$sp $DAGDIR/make_spectra.sub" >> $dag
  echo "VARS spectra_$sp species=\"$sp\" tag=\"spectra_$sp\"" >> $dag
  echo "RETRY spectra_$sp 1" >> $dag
  echo "PARENT ${sp}_data CHILD spectra_$sp" >> $dag
  ns=$((ns + 1))
done
for sp in pp auau; do
  echo "JOB norm_$sp $DAGDIR/make_norm.sub" >> $dag
  echo "VARS norm_$sp species=\"$sp\" tag=\"norm_$sp\"" >> $dag
  echo "RETRY norm_$sp 1" >> $dag
done
# trigger efficiency (p+p from its data histograms; Au+Au from trigger_efficiency/output), MC Glauber T_AA, and
# compute_raa.C after every input (DAG/run_macro.sh <macrodir> <macro> <arg or -> <output>)
macro_job() {  # name macro arg output parents...
  local name=$1 macro=$2 arg=$3 out=$4; shift 4
  echo "JOB $name $DAGDIR/macro.sub" >> $dag
  echo "VARS $name macro=\"$macro\" arg=\"$arg\" out=\"$out\" tag=\"$name\"" >> $dag
  echo "RETRY $name 1" >> $dag
  [ $# -gt 0 ] && echo "PARENT $* CHILD $name" >> $dag
  return 0
}
macro_job trigcorr_pp trigger_corr pp trigcorr_pp.root pp_data
macro_job trigcorr_auau trigger_corr auau trigcorr_auau.root
macro_job glauber glauber_taa - taa_auau.root
# p+p MBD-vertex efficiency (PPG12 definition, truth vertex reweighted per period; needs the per-run L of norm_pp) and the
# p+p non-collision background fraction (NPB template fit); both read the skims directly
macro_job vtxeff_pp vtx_eff_pp - vtxeff_pp.root norm_pp
macro_job ppbkg_pp pp_bkg_npbfit - ppbkg_pp.root vtxeff_pp   # uses the truth-vertex weights of vtxeff_pp.root
raa_parents="purity_pp purity_auau norm_pp norm_auau trigcorr_pp trigcorr_auau glauber vtxeff_pp ppbkg_pp add_pp_photon_sim add_pp_photon_di"
for par in $raa_parents; do grep -q "^JOB $par " $dag || { echo "ERROR: no DAG node $par for compute_raa"; exit 1; }; done
macro_job raa compute_raa - raa.root $raa_parents
macro_job ppg12cmp ppg12_compare - ppg12_compare.root raa   # p+p cross section vs the PPG12 note (reads raa.root)
echo "wrote $dag with $n histmaker jobs, $na add_MC_hists jobs, $np puritymaker jobs, $ns make_spectra jobs, 2 make_norm jobs,"
echo "  trigger_corr (2), glauber_taa, vtx_eff_pp, pp_bkg_npbfit, compute_raa and ppg12_compare"
echo "submit with: $DAGDIR/submit_histmaker_dag.sh"
