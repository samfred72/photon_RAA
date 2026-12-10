# PPG12-2 RDF implementation: final validation

**Historical validation:** the numerical results and measurements below describe
the accepted RDF implementation. Its executable code is preserved in local Git
tree `b32c0eb`; the direct C++ migration retires that code without changing these
recorded outcomes. See the [current workflow](../README.md) for active commands.

Completed 2026-09-15 on branch `PPG12-2-rdf-histogram-maker`. The native event
RDataFrame maker then handled the normal preparation, local/Condor worker, checked
merge, MBD import and pp yield/MC-closure workflow. The former scalar maker was
retained only in `tests/reference/`.

Final acceptance used clean analysis commit
`5fff44f6e43aa9f8114a0dc68909a23052cff0f4`. Subsequent report edits do not change
scientific code. The host was `sphnxuser06.sdcc.bnl.gov`, with ROOT 6.32.06,
Python 3.13.0 and RooUnfold 3.1.0. See the archived
[implementation contract](rdf-contract.md) and [original design](rdf-design.md).

## Acceptance outcome

All five implementation stages in the design are complete. Final acceptance
passed 104 comparisons of complete numerical outputs with zero reported
differences. The driver recorded 122 complete-output RDF runs plus 16 normal
chunk-worker jobs; each executed exactly one event loop. All allocated slots
processed events in the two- and four-worker measurements.

| Check | Result |
| --- | --- |
| Combined fixture suite at `5caf4e9` | 44 passed: 16 reference/shared utility, 12 raw input, 9 physics/RNG/schema and 7 workflow tests |
| Final workflow suite at `5fff44f` | 8 passed with every output prefix behind a directory symlink |
| Original frozen no-smearing snapshots | All six pp/AuAu data/signal/inclusive comparisons passed |
| Six shipped configurations, three products each | All 18 match the frozen maker without smearing; all 18 agree at one/four workers both without smearing and with the configured response |
| Larger inputs | All six products agree at one/two/four workers, after file reversal and after normal regrouped chunk merges |
| Repacked signal inputs | pp and AuAu outputs and candidate draws agree after changing cluster size to 777 events |
| Condor submit dry run | Six jobs request four CPUs and pass four RDF workers; explicit paths override submit defaults |

The fixture suite includes raw zero-reco events and association preservation,
selection boundaries, multiple matched candidates, joint ID/isolation efficiency,
nonfiducial matches, weighted response construction, malformed vectors, corrupt or
incompatible inputs, strict flag failures and duplicate/missing coverage. The
workflow suite verifies complete merge equality, MBD validation, finite positive
pp data yield and MC closure, generation checks, CPU allocation, aliased output
collisions, MBD self-import rejection and preservation of prior outputs on
processing failures. These last eight tests rerun the seven original workflow
tests and add the final destination checks; their counts are not disjoint.

The numerical contract checks all 40 main physics/QA objects, all four signal
response objects and original-input accounting. Keys/types, axes/labels, integer
counters and fill entries must agree exactly. Every weighted content, error,
Sumw2 value and histogram moment must agree within the predeclared tolerance
`1e-12 * max(1, abs(reference), abs(result))`. Checks include underflow/overflow,
TEfficiency passed/total histograms and settings, and every RooUnfold component.
Metadata, current dependencies, complete/disjoint original identities and paired
completion markers are checked separately. Stochastic outputs are compared to
the same keyed implementation; the old stream is compared with smearing disabled.

## Response reproducibility

The versioned RNG is `fnv1a64-splitmix64-mixmax17-gaus-v1`. Its full 64-bit seed
uses the configured seed, original release/product/part identity, source index,
original event identity and original candidate index. This deliberately changes
the former job-order random realization. The [RNG contract](rdf-contract.md)
and [golden vectors](../tests/rng_vectors.json) specify the byte encoding and
engine behavior.

The audit reads the actual response columns. Seed, Gaussian draw, smeared reco
pT, truth pT and weight agree exactly at one/two/four workers, with reversed
files, with repacked clusters and when candidates are collected from separate
chunks:

| Sample | Accepted matched candidates | Audit SHA-256 |
| --- | ---: | --- |
| pp signal MC | 471 | `059c0acbaed2bdfaf6a9ced622aa2d065565b3439098064f4c47547639e18136` |
| AuAu signal MC | 1,193 | `8d316378a678e21ab32d0e28d365d6af9291ea008dc5554b80d857685bf82168` |

The deterministic 100,000-draw distribution fixture passed its declared moment,
correlation and tail bounds: mean -0.005074, second moment 0.994281, fourth moment
2.959623, adjacent-product mean 0.000451, and 277 draws with absolute value above
three. Fixed-Gaussian fixtures verify that extra resolution affects only the
response and uses truth pT for its width. Multiple accepted reco candidates for
one truth photon remain multiple response entries; Miss/Fake calls remain absent.

## Prepared sample coverage and cost

The larger sample comprises 412 canonical original parts, 164,254 events,
60,135 reconstructed photons and 43,561 truth photons. It contains 658 populated
ROOT clusters. Empty original parts remain in the coverage ledger.

| Sample | Original part indices | Events | Reco / truth photons | Prepared MiB | Clusters | Maximum reco / truth per event |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| pp data | 0–199 | 1,441 | 1,447 / 0 | 5.198 | 202 | 2 / 0 |
| pp signal MC | 0, 715, 1429 | 42,000 | 5,849 / 17,280 | 9.492 | 70 | 4 / 3 |
| pp inclusive MC | 0, 715, 2858 | 42,000 | 1,536 / 247 | 6.548 | 70 | 4 / 2 |
| AuAu data | 11650–11849 | 1,813 | 1,822 / 0 | 5.274 | 190 | 2 / 0 |
| AuAu signal MC | 0, 718, 840 | 42,000 | 31,338 / 25,593 | 15.884 | 70 | 4 / 4 |
| AuAu inclusive MC | 0, 718, 2150 | 35,000 | 18,143 / 441 | 10.130 | 56 | 6 / 2 |

The raw parts occupy 1,371,148,408 bytes; the prepared ROOT shards occupy
55,077,702 bytes (52.526 MiB), excluding JSON manifests. AuAu inclusive part 2150
adds the higher-occupancy jet40 sample, reaching six reco candidates per event.
These are bounded selected inputs, not a full-release or maximum-occupancy survey.

Preparation is separate from analysis. The table records the native packer's
per-part timers, including reused parts, and the measured full preparation calls
for newly converted parts. The latter include hashing and publication work
outside the native timer. Costs span the initial preparation and the retained
acceptance attempts; none represents a cold-cache benchmark.

| Sample | Sum of archived native packer seconds, all parts | Newly converted parts / full call seconds | Attempt |
| --- | ---: | ---: | --- |
| pp data | 80.03 | 199 / 152.40 | a4 |
| pp signal MC | 9.73 | 2 / 8.11 | a4 |
| pp inclusive MC | 9.46 | 2 / 7.88 | a5 |
| AuAu data | 50.95 | 199 / 108.17 | a5 |
| AuAu signal MC | 16.04 | 2 / 12.69 | a5 |
| AuAu inclusive MC | 13.25 | 2 / 9.86 | a5 |

Each row initially reused one validated phase-one part. Final attempt a5 reused
all 200 pp data parts and all three pp signal parts from a4; its zero new
conversion time for those rows is cache reuse, not free initial preparation.
Original UUIDs, source/prepared MD5 values, bytes, counts, packer versions and
individual conversion times are retained in the archived input manifests.

## Analysis timing and memory

All times below are seconds for the complete action set. Each cell lists
one / two / four RDF workers. Graph timing includes node/action booking and the
single event loop; the whole call also includes preflight, dependency rechecks,
output finalization and checked publication. First and repeated calls use the
same prepared inputs in an already loaded process after input scanning. They
are not cold-cache timings, and there is one measurement per table entry.

| Sample | First graph, 1 / 2 / 4 | Repeated graph, 1 / 2 / 4 | Repeated whole call, 1 / 2 / 4 |
| --- | ---: | ---: | ---: |
| pp data | 0.609 / 1.173 / 1.430 | 0.548 / 1.150 / 1.289 | 3.247 / 4.039 / 4.048 |
| pp signal MC | 1.579 / 0.876 / 0.581 | 1.565 / 1.072 / 0.551 | 1.787 / 1.299 / 0.734 |
| pp inclusive MC | 1.339 / 0.871 / 0.489 | 1.362 / 0.869 / 0.492 | 1.519 / 1.048 / 0.656 |
| AuAu data | 0.565 / 1.244 / 1.125 | 0.579 / 1.255 / 1.327 | 3.940 / 4.217 / 4.282 |
| AuAu signal MC | 1.635 / 0.866 / 0.545 | 1.642 / 0.878 / 0.697 | 1.886 / 1.128 / 0.980 |
| AuAu inclusive MC | 1.237 / 0.763 / 0.459 | 1.225 / 0.886 / 0.582 | 1.507 / 1.172 / 0.851 |

Four workers speed up the repeated MC graphs by 2.10–2.84 times. The small data
files run faster with one worker; one remains the default. Slot counts establish
actual parallel work: the repeated pp signal run distributes 42,000 events as
7,000 / 11,000 / 11,000 / 13,000, and AuAu signal as
12,000 / 11,000 / 12,000 / 7,000. The archived results include every slot count.

The full acceptance driver took 566.87 s, including 20.72 s of initial code/library
loading. Additional first-use JIT/setup occurs in the early reference calls. Its
peak resident memory was 1,384,544 KiB (1,352.1 MiB), cumulative across preparation,
ROOT/JIT, snapshots and all graph runs in that process. A separate fresh ROOT
process preparing AuAu signal part 840 took 18.08 s and peaked at 681,656 KiB
(665.7 MiB). These measurements do not establish a maximum production job memory
requirement or full-release throughput.

## Scope and evidence

External MBD/vertex corrections and luminosity scalers remain external inputs.
An empty MBD source retains documented unit placeholders. AuAu final
normalization still requires MB event counts and T_AA; the shipped `lumi: 1.0`
is exploratory. This implementation preserves those existing boundaries.
Acceptance exercised scratch publication and a real Condor dry run. It did not
submit Condor jobs, convert the full release or replace production outputs.

Final checkpoints finished/passed with zero changed dependencies:

- `2026-09-15-PPG12-2-rdf-suite-a2`: combined 44-test suite.
- `2026-09-15-PPG12-2-rdf-workflow-a3`: final eight-test workflow suite.
- `2026-09-15-PPG12-2-rdf-acceptance-a5`: complete real-input acceptance.

The checkpoint helper reports partial input coverage and an unknown reuse
assessment because this is bounded validation; its execution/validation result
is passed. Exact dependencies and explicit subset coverage are recorded by the
plan and input manifests. Historical failed attempts are retained with their
corrections, including ROOT write handling, weighted TEfficiency settings/merge,
RooUnfold setup entries, Cling library loading and final path/audit serialization
checks.

The [final results](../.analysis-context/PPG12-2-rdf-completion-20260915/acceptance-a5-results.json),
[frozen plan](../.analysis-context/PPG12-2-rdf-completion-20260915/acceptance-a5-plan.json),
[execution log](../.analysis-context/PPG12-2-rdf-completion-20260915/acceptance-a5-run.txt),
[fixture log](../.analysis-context/PPG12-2-rdf-completion-20260915/suite-a2-unit.txt),
[final workflow log](../.analysis-context/PPG12-2-rdf-completion-20260915/workflow-a3-unit.txt) and
[Condor dry-run record](../.analysis-context/PPG12-2-rdf-completion-20260915/condor-dry-run.json) are archived in the bookkeeping
repository through `.analysis-context`. The same directory contains all six
input-manifest collections, preparation summaries and both response audits.
ROOT binaries remain in scratch storage under
`/tmp/ppg12-2-rdf-acceptance-20260915-a5`; its reused prepared cache is under
`/tmp/ppg12-2-rdf-acceptance-20260915-a3/cache`.

To inspect the retired acceptance driver from the repository root:

```bash
git show b32c0eb:efficiencytool/photonjet/tests/rdf_acceptance.py
```

To reconstruct its code dependencies in a new directory before planning a rerun:

```bash
mkdir /tmp/ppg12-rdf-archive-new
git archive b32c0eb efficiencytool | tar -x -C /tmp/ppg12-rdf-archive-new
```

Use the archived [validation commands](rdf-contract.md#full-validation), the
complete archived dependency set and a new checkpoint. The saved plan contains
absolute paths and hashes for the reported run; scratch paths must still exist
or be recreated and frozen in a new plan. Reconstructing code does not recreate
the original environment, input datasets or bookkeeping evidence.
