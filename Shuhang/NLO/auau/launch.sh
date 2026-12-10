#!/bin/bash
# usage: launch.sh <workdir>   (runs JETPHOX inside the SL7 container, in the background)
B=${AUAU_JETPHOX_WORK:-$PWD}
HERE=$(cd $(dirname $0) && pwd)
nohup singularity exec -B /sphenix/u -B /sphenix/user -B /gpfs02 /cvmfs/sphenix.sdcc.bnl.gov/singularity/rhic_sl7.sif $HERE/run.sh $B/$1 > $B/$1/launch.log 2>&1 &
echo "launched $1 pid $!"
