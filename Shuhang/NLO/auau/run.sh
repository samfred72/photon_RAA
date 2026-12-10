#!/bin/bash
export USER="$(id -u -n)"; export LOGNAME=${USER}; export HOME=/sphenix/u/${USER}
source /sphenix/u/shuhang98/setupSL7.sh > /dev/null 2>&1
export LHAPDF_DATA_PATH=$(cd $1/.. && pwd)/lhapdf_custom:/cvmfs/sft.cern.ch/lcg/external/lhapdfsets/current:/cvmfs/sphenix.sdcc.bnl.gov/gcc-12.1.0/opt/sphenix/core/LHAPDF-6.5.3/share/LHAPDF
cd $1
date > run_time.log
/usr/bin/time -v ./runrhic.exe > run_stdout.log 2> run_stderr.log
date >> run_time.log
