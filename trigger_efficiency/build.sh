#!/bin/bash
# Build trigeff (run on SDCC).
set -e
cd "$(dirname "$0")"
source /opt/sphenix/core/bin/sphenix_setup.sh -n new >/dev/null 2>&1
JSON=-I/cvmfs/sphenix.sdcc.bnl.gov/alma9.2-gcc-14.2.0/opt/sphenix/core/json-3.11.3/include
g++ -O2 -Wall -o trigeff trigeff.cc $(root-config --cflags --libs) $JSON
echo "built: trigeff"
