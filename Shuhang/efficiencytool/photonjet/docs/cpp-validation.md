# PPG12-2 direct C++ maker: implementation and validation

**Implementation and validation complete.** Shipping production code is
`1e35f000caa332c386909df48a63d9f40adee4ca`: all 35 fixtures, the documented ROOT
invocation and the Condor dry run passed after retirement. Real-input acceptance
passed at clean `26ec149844961a5f7693e5d131063fba988a3677`.

The [approved plan](cpp-simplification-plan.md) defines the structure. The
[RDF reference](rdf-validation.md) was accepted at `5fff44f`, preserved in tree
`b32c0eb`. [Frozen scalar code](../tests/reference/) supplies one-cell titles and
no-smearing values; accepted RDF outputs supply configured-smearing numerics.
These reference roles remain explicit; neither title nor numeric checks are waived.

## Structure and supported layouts

The [maker](../histmakers/PhotonJetHistMaker.C) visibly performs setup, booking,
event/reco/truth loops, direct ROOT fills and publication. The reader loads one
original part and streams link/jet summaries. Physics helpers return decisions
and weights; typed histogram groups own their objects exclusively.

`histograms[centrality][eta]` is sized from configured edges. One booker creates
every cell's spectra, photon QA, efficiencies and signal response. Seven global
QA objects and source/event accounting stay outside the grid. Adding a centrality
class changes configuration; no observable-specific arrays or loops are copied.

Centrality intervals are `[low, high)`. Eta has strict outer boundaries and shared
edges in the higher bin. pp has one inclusive centrality slot. Matching and
conditional efficiencies use the same cell; cross-eta associations follow the
unmatched policy in the reco cell. RNG keys exclude cell indices. Multi-cell
objects carry `_cent{index}_eta{index}`; one-cell names/titles stay unchanged.

The normal workflow consumes original indexed lists and uses one CPU per worker.
Plans, fingerprints, dependencies and completion markers bind exact coverage and
layout to backend `photonjet-cpp-v1`. Checked merging corrects efficiency/response
objects per cell. Yield, MBD injection and local plotting reject unsupported
multi-cell inputs; future AuAu class-specific normalization remains separate.

## Fixture and real-input results

Checkpoint `2026-09-15-PPG12-2-cpp-suite-a4` at clean `08b587a` passed
**35 fixtures in 105.770 s**, with zero changed dependencies. The [suite log](../.analysis-context/PPG12-2-cpp-implementation-20260915/suite-a4-unit.txt)
covers raw schema/identity and association failures, weights/selection boundaries,
zero-reco events, conditional efficiencies, response/RNG vectors and distribution,
three-centrality × two-eta routing/merges, source/output protection, MBD validation,
consumer guards, failure preservation and positive finite pp yield/MC closure.

Checkpoint `2026-09-15-PPG12-2-cpp-acceptance-a3` also finished with zero changed
dependencies. On `sphnxuser06.sdcc.bnl.gov`, ROOT 6.32.06/Python 3.13.0, it passed:

- **102 complete comparisons**, with zero numeric and zero title mismatches.
- **64 isolated maker runs plus 34 chunk jobs** in 12 checked partitions:
  98 completed maker calls, all serial with one event loop.
- All six original no-smearing references and 36 shipped-config/product/mode
  cases, plus larger inputs, repeated calls, reversed files and regrouped merges.
- Six exact candidate audits: **1,664 distinct candidates**, compared across
  4,992 rows from direct, reversed and regrouped runs.

Comparison requires exact types/inventories, axes/labels, integer counts and
entries. Weighted contents/errors/Sumw2/moments use
`1e-12 * max(1, abs(reference), abs(result))`, including flow bins, efficiency
settings and every RooUnfold component. Internal titles follow the scalar
reference; keyed draws follow the accepted RDF realization.

| Bounded sample | Parts | Events | Reco photons | Truth photons |
| --- | ---: | ---: | ---: | ---: |
| pp_data | 200 | 1,441 | 1,447 | 0 |
| pp_signal | 3 | 42,000 | 5,849 | 17,280 |
| pp_inclusive | 3 | 42,000 | 1,536 | 247 |
| auau_data | 200 | 1,813 | 1,822 | 0 |
| auau_signal | 3 | 42,000 | 31,338 | 25,593 |
| auau_inclusive | 3 | 35,000 | 18,143 | 441 |
| Total | 412 | 164,254 | 60,135 | 43,561 |

These original parts occupy 1,371,148,408 bytes. Their identities were verified
before reuse. Audits reproduce 471 pp and 1,193 AuAu accepted candidates exactly,
including identity, seed, Gaussian, reco/truth values and weight. Joined-row hashes:

- pp: `059c0acbaed2bdfaf6a9ced622aa2d065565b3439098064f4c47547639e18136`.
- AuAu: `8d316378a678e21ab32d0e28d365d6af9291ea008dc5554b80d857685bf82168`.

## Timing and memory

Times below are seconds. Each first/repeated call uses a fresh process; filesystem
caches were uncontrolled. Repeated runs therefore do not reuse an initialized ROOT
process. The full driver took 2,232.47 s; maximum isolated RSS was 849.6 MiB and
the parent high-water mark was 874.7 MiB.

| Sample | First / repeat preflight | Repeat load | Repeat fill | First / repeat maker call | Repeat process wall | Repeat RSS MiB |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| pp_data | 52.393 / 1.111 | 1.534 | 0.017 | 64.675 / 12.168 | 27.790 | 725.8 |
| pp_signal | 26.281 / 0.708 | 6.939 | 0.066 | 40.759 / 15.128 | 24.590 | 772.9 |
| pp_inclusive | 23.026 / 0.870 | 7.224 | 0.013 | 39.687 / 17.777 | 34.930 | 777.1 |
| auau_data | 87.357 / 1.316 | 1.797 | 0.011 | 96.846 / 13.579 | 29.260 | 727.4 |
| auau_signal | 4.174 / 1.915 | 12.931 | 0.118 | 28.409 / 25.091 | 39.140 | 842.2 |
| auau_inclusive | 2.849 / 1.711 | 10.610 | 0.017 | 21.735 / 23.277 | 39.740 | 846.7 |

Maker-call time includes source checks, reading, filling and publication.
`analysis_seconds` ends before final source rechecks/output writing; process wall
time also includes imports, verification and snapshot export. Historical one-worker
RDF calls used prepared inputs in a loaded process and excluded conversion. Their
cumulative RSS differs from isolated peaks. These execution boundaries and shared
caches prevent a production speedup claim. Loading/checking dominates these direct
runs; bounded samples do not establish full-release throughput or maximum memory.

Empty booking allocated 212,464 cell-buffer bytes for one cell and 1,274,784 for
six, exactly sixfold; global buffers stayed 84,264 bytes. Counts include content,
Sumw2 and efficiency/response internals, excluding axes, object overhead and lazy
allocations. Both observed resident increases were 608 KiB; allocator/ROOT effects
make RSS deltas unsuitable as an allocation scaling ratio. Inputs were not loaded.

## Corrections retained in the evidence

| Finding | Correction |
| --- | --- |
| suite-a1: yaml-cpp iterator assignment would not compile | Clone the job into an explicit `YAML::Node`; no physics run occurred. |
| suite-a2: incorrect negative truth-jet expectation | Fix the test: present raw pT `-1` has count 1; only a missing jet has count 0. Reader/stitching semantics were unchanged. |
| suite-a3: malformed `truth_photon_phi` fixture failed in Python | Use integer zero with the deliberately wrong `Int_t` branch so the reader rejection is reached. |
| Real-input planning: file-header/directory UUID mismatch | Use PyROOT `TFile::GetUUID` and add a fixture with deliberately different UUIDs. |
| acceptance-a2: eight internal efficiency titles differed from RDF | Use scalar title references with RDF full-smearing numerical references; the maker already matched scalar titles. |

The last partial attempt had eight direct runs and 21 comparisons with zero
numeric differences before the title-expectation failure. Its results are retained
separately; the completed a3 totals above describe the corrected acceptance.

## Maintained code size and final checks

The post-retirement inventory counts all production C++/Python physical lines,
including shared I/O, plotting, comments and blanks. Against `b32c0eb`, the current
tree has C++ 3,165 → 3,149 lines (17 → 16 files), Python 1,580 → 1,634
(7 → 6 files), and total 4,745 → 4,783 (+38). This includes removal of the unused
24-line production `RunProvenance` helper. The CLI checks required no code fixes.
Total code size is roughly flat and Python grew. The benefit is visible control
flow, scalable booking and removal of conversion/cache machinery; no large total
LOC reduction is claimed. Tests/acceptance and frozen references are separate;
freezing Config/IO expands the scalar reference from four files to six.

Checkpoint `2026-09-15-PPG12-2-cpp-final-a1` passed at clean `1e35f00`, with
[zero changed dependencies](../.analysis-context/PPG12-2-cpp-implementation-20260915/final-a1-observation.json):

- [All 35 fixtures](../.analysis-context/PPG12-2-cpp-implementation-20260915/final-a1-unit.txt) passed in **86.073 s**; the [whole Python process](../.analysis-context/PPG12-2-cpp-implementation-20260915/final-a1-results.json) took 96.532 s.
- The documented [bare ROOT invocation](../.analysis-context/PPG12-2-cpp-implementation-20260915/final-a1-standalone-result.json) processed two parts/2,600 events and published a verified response with 1,280 entries. The existing dependency loader worked.
- An actual [Condor dry run](../.analysis-context/PPG12-2-cpp-implementation-20260915/final-a1-condor-result.json) produced six jobs, each requesting one CPU, with all five worker arguments verified; `submitted` was false.
- Post-retirement static checks passed for 13 Python files and three shell scripts, with no retired-code references. The [static report](../.analysis-context/PPG12-2-cpp-implementation-20260915/final-static-review.json) records the inventory and documentation-link checks.

No Condor jobs were submitted or plots rendered. Acceptance used isolated scratch
outputs; production outputs remain unchanged. External MBD/scalers and AuAu MB
counts/T_AA remain required for normalization.

The bookkeeping archive retains the [summary](../.analysis-context/PPG12-2-cpp-implementation-20260915/acceptance-a3-report-summary.md),
[full results](../.analysis-context/PPG12-2-cpp-implementation-20260915/acceptance-a3-results.json),
[sealed plan](../.analysis-context/PPG12-2-cpp-implementation-20260915/acceptance-a3-plan.json),
[timings](../.analysis-context/PPG12-2-cpp-implementation-20260915/acceptance-a3-timings.json),
[commands](../.analysis-context/PPG12-2-cpp-implementation-20260915/acceptance-a3-commands.json),
[retry notes](../.analysis-context/PPG12-2-cpp-implementation-20260915/attempt-notes.md) and
[structural review](../.analysis-context/PPG12-2-cpp-implementation-20260915/structure-review.md).
