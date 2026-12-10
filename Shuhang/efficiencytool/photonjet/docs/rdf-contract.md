# Photonjet native event RDataFrame (PPG12-2)

**Historical contract:** this records the RDF implementation accepted on
2026-09-15. Its production code and preparation commands have been retired by
the direct C++ migration. See the [current workflow](../README.md) for active
commands and [the archived design](rdf-design.md) for the original proposal.
The implementation and scripts described below are preserved in Git tree
`b32c0eb` under `efficiencytool/photonjet/rdf/` and
`efficiencytool/photonjet/tests/`. Executable paths and commands in this document
refer to that archived tree, not the current checkout.

From the repository root, inspect an archived executable with, for example:

```bash
git show b32c0eb:efficiencytool/photonjet/tests/rdf_acceptance.py
```

A rerun needs the complete archived dependencies and checked source inputs in a
new isolated run directory; extracting a single script does not recreate them.
The preserved numerical evidence is summarized in [the validation report](rdf-validation.md).

## Prepare a bounded set

Create a JSON spec with explicit canonical indices from the original product's
`files.txt`. A relocated copy of that list can point to relocated source files;
keep its order, release ID and product unchanged. An index is never a chunk-local
number. The source ROOT UUID and content fingerprint identify the original file.

```json
{
  "schema_version": 1,
  "release_id": "PhotonJetTrees_v1.0",
  "product": "simulation/pp_photonjet",
  "master_list": "/sphenix/tg/tg01/bulk/jbennett/PhotonJetTrees_v1/simulation/pp_photonjet/files.txt",
  "part_indices": [0, 1]
}
```

After sourcing the normal environment, from the photonjet directory:

```bash
root -l -b -q -e 'gSystem->Load("/sphenix/u/shuhang98/install/lib64/libyaml-cpp.so");' \
  'rdf/PrepareInputs.C("/tmp/spec.json","/tmp/prepared-new",1000)'
```

The output directory must be new. Each original part produces one ROOT file,
with the `PhotonJetEvents` TTree. A JSON manifest records schema/packer versions,
canonical coverage, source and prepared identities, object counts, cluster layout,
and conversion time. MD5 is a content-change detector; the validation driver also
records full SHA-256 hashes. Preparation stages every file in a private sibling
directory, validates the manifest, then publishes the directory with Linux
`renameat2(RENAME_NOREPLACE)`. A failed run removes only its private staging files.

`InputSchema.h` specifies ordinary scalar and `std::vector<T>` branches. It keeps
all events and their full `(original_part_id, source_file_index, event_id_hi,
event_id_lo)` identity, original tree row positions, all photon inputs/flags,
truth collections and photon-to-truth indices. It checks event copies on photon
rows, orphan objects, duplicate identities, scalar types, and link indices/IDs.
NaNs and raw unit-weight sentinels are preserved. Preparation applies no cuts,
weights, sample windows, calibration, smearing or histogram binning.

The large link and truth-jet trees are streamed. Only class `(1,1,0)` photon links
and the leading truth-jet pT/count are retained, as required by the histogram
contract. Other jet observables require a later schema. Missing link/jet trees
are recorded explicitly; analysis rejects an unavailable requested
matching or stitching mode. Simulation requires `truthPhotons`; AuAu data requires
its three MB/selection flags. Memory is bounded by one original part.

The positive cluster interval controls `TTree::SetAutoFlush`, documented by
[ROOT 6.32](https://root.cern.ch/doc/v632/classTTree.html). Read the manifest through
`PJEvents::PreparedFiles` before constructing a multi-file dataframe; it rejects
incomplete/duplicate coverage, incompatible versions and changed prepared files.
`RDataFrame` supports the resulting vector columns directly
([ROOT API](https://root.cern.ch/doc/v632/classROOT_1_1RDataFrame.html)).

## Validate

```bash
python -m unittest discover -s tests -p test_rdf_inputs.py -v
python tests/rdf_phase1.py plan --outdir /tmp/ppg12-2-rdf-phase1-new
# Commit and record a new analysis checkpoint before the run.
python tests/rdf_phase1.py run --outdir /tmp/ppg12-2-rdf-phase1-new
```

The real-file check is explicitly limited to six representative original parts:
pp/AuAu data, signal and inclusive. It compares every retained raw column,
association and original row position independently with uproot, including double
bit patterns. A test-only unpacking recreates the frozen maker's scalar inputs
using prepared values, then compares the full resolution-disabled output contract:
axes, flow bins, contents, errors, Sumw2, entries/statistics, efficiency passed/total
histograms and settings, response components and run metadata. This checks the input boundary. The graph, RNG, normal workflow and bounded
scaling are covered by the additional checks below.


## Analyze a prepared list

A job input is one prepared `manifest.json` or a `.list` containing absolute paths
to manifests. All original parts in every manifest belong to this one graph.
After preparing inputs, the direct diagnostic API is:

```bash
root -l -b -q -e 'gSystem->Load("libRooUnfold");' \
  'rdf/PhotonJetRDF.C("/absolute/config.yaml","sim_signal","/tmp/prepared-new/manifest.json","diagnostic",4)'
```

Normal jobs use `scripts/workflow.py worker`, which also validates their sealed
assignment and CPU allocation. Runtime workers are separate from YAML physics.
Named helpers define event decisions, calibrated photon selections, truth-sized
efficiency flags and candidate-sized response values. Every native Count/Histo
result is booked before the first access. Output provenance records `graph_runs`
(required to be one), `workers`, event counts per active slot and graph time.

Per-slot state is limited to response-prior evaluators, native ROOT action
accumulators and execution counters. Event physics has no mutable global state.
Efficiency objects are built from weighted passed/total histograms after the
loop, with Sumw2, weighted mode, kBUniform and the reference confidence settings.
The response adapter copies native projections and matrix into an empty
RooUnfoldResponse, retains its constructor setup entries and leaves fakes empty.

## Reproducible response draws

The policy identifier is `fnv1a64-splitmix64-mixmax17-gaus-v1`, with ROOT 6.32.06
recorded as a dependency. The current YAML seed remains a positive integer,
default 42. Each candidate receives its own nonzero **64-bit** engine seed:

1. FNV-1a64 starts at `14695981039346656037` with multiplier `1099511628211`.
2. Hash the ASCII domain `PJRDF-RNG-v1`, then the configured seed and part-string
   byte length as unsigned 64-bit little-endian integers, then the part bytes.
3. Hash source-file index, event ID high, event ID low and original candidate
   position as unsigned 64-bit little-endian integers.
4. Apply the SplitMix64 finalization specified in `Physics.h` (including its
   initial golden-ratio addition); remap zero to `0x9e3779b97f4a7c15`.
5. Seed native `TRandomMixMax17` with the full 64-bit value and take `Gaus(0,1)`.

The part string includes the original release/product/part index. Derived file
paths, packing boundaries, `rdfentry_`, slots and chunk numbers never enter this
key. Repacking preserves candidate positions. Changes to the upstream release's
original identity are outside this invariance promise. Smearing uses the keyed
Gaussian only for response ET; selection and efficiency values stay unsmeared.

[`tests/rng_vectors.json`](../tests/rng_vectors.json) retains the native-engine reference vectors
originally stored as `tests/rdf_rng_vectors.json`. Physics
fixtures independently implement the byte encoding and check high identity bits,
fixed response widths, 100,000-draw moment/tail/correlation bounds and the full
RooUnfold components. The archived `tests/rdf_acceptance.py` audits the actual response column's
seed, Gaussian, reco, truth and weight as exact hexadecimal values across workers,
file order, chunk grouping and changed packing clusters.

## Full validation

```bash
python3 -m unittest discover -s tests -p test_rdf_physics.py -v
python3 -m unittest discover -s tests -p test_rdf_workflow.py -v
python3 tests/rdf_acceptance.py plan --outdir /tmp/ppg12-2-acceptance-new
# Commit code and start a numerical checkpoint before executing the frozen plan.
python3 tests/rdf_acceptance.py run --outdir /tmp/ppg12-2-acceptance-new
```

Numeric comparisons require exact object types/inventories, axes, labels, fill
entries and integer QA/accounting. Weighted bin contents, errors, Sumw2 and moments
use `1e-12 * max(1, abs(reference), abs(result))`, declared before the run. The
six original no-smear snapshots are reused; every shipped config also runs against
the frozen maker. No-smear and full responses are compared across worker counts.
The larger bounded sample uses 200 original data parts per system and three MC
parts per product, including higher-occupancy AuAu samples. Conversion, clusters,
occupancy, first/warm graph time, end-to-end time and peak process RSS are recorded
separately. The driver also checks the normal planner, worker and staged merger.
