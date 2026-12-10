#!/usr/bin/env bash
# The PPG12 chain over one variation set of scripts/make_variations.py (configs/<system>/syst/<nominal>/manifest.json).
#
#   scripts/run_variations.sh <manifest.json> submit   spectrum jobs: data and simulation of the "full" variations and of a
#                                                      nominal with its own config, simulation of the "sim" ones
#   scripts/run_variations.sh <manifest.json> merge    merge_photonjet.sh of each submitted product once its cluster has
#                                                      left the queue, until all are merged
#   scripts/run_variations.sh <manifest.json> yield    ppg12_yield.sh of the nominal and of every variation, then
#                                                      plotting/build_iso_generator_variant.C for the derived ones
#   scripts/run_variations.sh <manifest.json> syst     plotting/calc_syst_bdt.py --manifest, ROOT files in
#                                                      results/photonjet/syst_<nominal>, figures in figures/syst_<nominal>
#
# The submitted clusters are listed in logs/syst_<nominal>_clusters.txt (config product cluster). submit and merge need a
# python3 with ruamel (photonjet_common.sh), merge and yield ROOT with yaml-cpp, syst a python3 with PyROOT and ruamel
# (calc_syst_bdt.py imports make_bdt_variations), e.g. a venv on the sPHENIX python with the sPHENIX PYTHONPATH.
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
MANIFEST="$(readlink -e "${1:?missing manifest}")"
STAGE=${2:?missing stage}
cd "$HERE"
NOMINAL=$(python3 -c 'import json, sys; print(json.load(open(sys.argv[1]))["nominal"])' "$MANIFEST")
CLUSTERS=$HERE/logs/syst_${NOMINAL}_clusters.txt
RESULTS=$(cd "$HERE/../results" && pwd)
declare -A PARTS=([data]=500 [sim_signal]=250 [sim_inclusive]=250)   # parts per job (the response smearing is drawn per part)

# "kind config var_type" for the nominal (kind "nominal" with its own config, "existing" otherwise) and every variation
entries() {
    python3 - "$MANIFEST" <<'EOF'
import json, sys
m = json.load(open(sys.argv[1]))
print('nominal' if m['nominal_config'] != m['source_config'] else 'existing', m['nominal_config'], m['nominal'])
for v in m['variants']:
    print(v['kind'], v['config'] or '-', v['var_type'])
EOF
}

case "$STAGE" in
submit)
    mkdir -p "$HERE/logs"
    while read -r kind config var_type; do
        case "$kind" in
            nominal|full) products="data sim_signal sim_inclusive" ;;
            sim) products="sim_signal sim_inclusive" ;;
            *) continue ;;
        esac
        for product in $products; do
            out=$(./submit_photonjet.sh "$config" spectrum "$product" "${PARTS[$product]}")
            echo "$out"
            cluster=$(sed -n 's/.*submitted to cluster \([0-9]*\)\..*/\1/p' <<< "$out")
            [[ -n $cluster ]] || { echo "no cluster for $config $product" >&2; exit 1; }
            echo "$config $product $cluster" >> "$CLUSTERS"
        done
    done < <(entries)
    ;;
merge)
    [[ -s $CLUSTERS ]] || { echo "no submitted clusters in $CLUSTERS" >&2; exit 1; }
    mapfile -t pending < "$CLUSTERS"
    failed=0
    while ((${#pending[@]})); do
        left=()
        for job in "${pending[@]}"; do
            read -r config product cluster <<< "$job"
            if ! queued=$(condor_q "$cluster" -af ClusterId 2>/dev/null) || [[ -n $queued ]]; then left+=("$job"); continue; fi
            log=$HERE/logs/syst_${NOMINAL}_merge_$(basename "$config" .yaml)_$product.log
            if ./merge_photonjet.sh "$config" spectrum "$product" > "$log" 2>&1; then echo "$(date +%F_%H:%M) merged $config $product"
            else echo "$(date +%F_%H:%M) MERGE FAILED $config $product ($log)"; failed=1; fi
        done
        pending=("${left[@]}")
        ((${#pending[@]})) && sleep 120
    done
    ((failed == 0)) || { echo "a merge failed" >&2; exit 1; }
    ;;
yield)
    while read -r kind config var_type; do
        if [[ $kind == derived ]]; then
            (cd "$HERE/../../plotting" && root -l -b -q "build_iso_generator_variant.C(\"$NOMINAL\", \"$var_type\")") \
                > "$HERE/logs/syst_${NOMINAL}_yield_$var_type.log" 2>&1 < /dev/null
        else
            ./ppg12_yield.sh "$config" > "$HERE/logs/syst_${NOMINAL}_yield_$var_type.log" 2>&1 < /dev/null
        fi
        [[ -s $RESULTS/Photon_final_$var_type.root ]] || { echo "no Photon_final_$var_type.root (logs/syst_${NOMINAL}_yield_$var_type.log)" >&2; exit 1; }
        echo "$(date +%F_%H:%M) yield $var_type"
    done < <(entries)
    ;;
syst)
    python3 "$HERE/../../plotting/calc_syst_bdt.py" --manifest "$MANIFEST" --results "$RESULTS" \
        --outdir "$RESULTS/photonjet/syst_$NOMINAL" --figdir "$HERE/figures/syst_$NOMINAL"
    ;;
*) sed -n '2,15p' "$0" >&2; exit 2 ;;
esac
