#!/usr/bin/env bash
# Write lists/<system>_<product>.list from the collaborator_v2 PhotonJetTrees, or with argument v3 or v4
# lists/<system>_<product>_<release>.list from collaborator_v3 or collaborator_v4 (p+p alone, its simulation parts are
# the collaborator_v3 files), one path per line.
# The release holds one directory per generator sample (simulation) or per run (data), each with
# part-N.root files. Double-interaction samples join the signal or inclusive list of their kind.
set -euo pipefail
shopt -s nullglob
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
VERSION=${1:-v2}
[[ $VERSION == v[234] ]] || { echo "release must be v2, v3 or v4" >&2; exit 2; }
RELEASE=/sphenix/tg/tg01/bulk/jbennett/thesisAna/recoiljets/collaborator_$VERSION
SUFFIX=$([[ $VERSION == v2 ]] && echo "" || echo "_$VERSION")

declare -A PATTERNS=(
    [pp_data]="pp_data/*/part-*.root"
    [pp_sim_signal]="pp_sim/run28_photonjet*/part-*.root pp_sim/DI/run28_photonjet*_double/part-*.root"
    [pp_sim_inclusive]="pp_sim/run28_jet*/part-*.root pp_sim/DI/run28_jet*_double/part-*.root"
    [auau_data]="auau_data/*/part-*.root"
    [auau_sim_signal]="auau_sim/run28_embeddedPhoton*/part-*.root"
    [auau_sim_inclusive]="auau_sim/run28_embeddedJet*/part-*.root"
)

mkdir -p "$HERE/lists"
for name in $(printf '%s\n' "${!PATTERNS[@]}" | sort); do
    lane=${PATTERNS[$name]%%/*}
    [[ -d $RELEASE/$lane ]] || { echo "$name$SUFFIX: no $lane in collaborator_$VERSION"; continue; }
    (cd "$RELEASE" && for path in ${PATTERNS[$name]}; do echo "$RELEASE/$path"; done) | sort > "$HERE/lists/$name$SUFFIX.list"
    echo "$name$SUFFIX: $(wc -l < "$HERE/lists/$name$SUFFIX.list") parts"
done
