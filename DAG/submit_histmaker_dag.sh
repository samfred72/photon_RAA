#!/bin/bash
# Submit DAG/histmaker.dag (built by make_histmaker_dag.sh). Run on an SDCC user node.
# SDCC requires every job's condor log, including DAGMan's own, to be in /tmp, so the DAG is copied to
# /tmp/$USER/photon_raa_histmaker and submitted from there (as PPG18_production/run_production.sh does);
# DAGMan's debug log (histmaker.dag.dagman.out) is written to DAG/.
set -e
DAGDIR=/sphenix/user/samfred/projects/photon_raa/DAG
TMPDIR_DAG=/tmp/$USER/photon_raa_histmaker
[[ -s $DAGDIR/histmaker.dag ]] || { echo "missing $DAGDIR/histmaker.dag - run make_histmaker_dag.sh"; exit 1; }
rm -rf $TMPDIR_DAG && mkdir -p $TMPDIR_DAG && cp $DAGDIR/histmaker.dag $TMPDIR_DAG/
rm -f $DAGDIR/histmaker.dag.dagman.out
cd $TMPDIR_DAG && condor_submit_dag -batch-name photon_raa_histmaker -outfile_dir $DAGDIR histmaker.dag
echo "progress: tail $DAGDIR/histmaker.dag.dagman.out ; job logs in $DAGDIR/logs"
