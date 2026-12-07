#!/bin/bash
# Build the skimmer and its bookkeeping tools (run on SDCC).
set -e
cd "$(dirname "$0")"
source /opt/sphenix/core/bin/sphenix_setup.sh -n new >/dev/null 2>&1
JSON=-I/cvmfs/sphenix.sdcc.bnl.gov/alma9.2-gcc-14.2.0/opt/sphenix/core/json-3.11.3/include
g++ -O2 -Wall -o skim_photon_raa skim_photon_raa.cc $(root-config --cflags --libs) -lTreePlayer
g++ -O2 -Wall -std=c++17 -o make_joblists make_joblists.cc $JSON
g++ -O2 -Wall -o check_jobs check_jobs.cc $(root-config --cflags --libs) $JSON
g++ -O2 -Wall -o skim_keep skim_keep.cc $(root-config --cflags --libs) -lTreePlayer
echo "built: skim_photon_raa make_joblists check_jobs skim_keep"
