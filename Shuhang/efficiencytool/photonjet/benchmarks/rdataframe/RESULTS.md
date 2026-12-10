# Photonjet RDataFrame evaluation — 2026-09-14

**Historical results:** this report retains the experiment's original numerical
claims and recommendation. The benchmark executables have since been retired;
their source is preserved in local Git tree `b32c0eb` under
`efficiencytool/photonjet/benchmarks/rdataframe/`. All commands below are the
historical commands, not current workflow instructions. See the
[current photonjet workflow](../../README.md) and the [archive retrieval note](README.md).


**Recommendation: retain the current production maker for now.** RDataFrame is
viable and gives a useful improvement for the tested AuAu inclusive sample, but
this hybrid prototype does not simplify the event/truth relationships enough to
justify replacing the complete maker. Use RDF selectively for new single-tree
histograms or QA. If optimizing the existing maker, first measure narrower branch
reading or a streaming TTreeReader implementation; this experiment does not
isolate how much of the gain comes from selective reading alone.

Both backends read the existing native ROOT TTrees. PJ::Photon and the other
reader structs are temporary C++ records. RDataFrame changes the analysis API;
it does not require changing the on-disk format. Its Define/Filter/Histo interface
and lazy action execution are documented in the
[ROOT 6.32 RDataFrame guide](https://root.cern.ch/doc/v632/classROOT_1_1RDataFrame.html).

The table gives median processing seconds for three warmed repetitions of four
input parts, after one initial repetition. “Classic” means the benchmark's
matched-workload loop using the current reader, not the complete production
macro. RDF 1 disables implicit multithreading; RDF 2 configures two workers.

| Sample | Events per repetition | Classic (s) | RDF 1 (s) | RDF 2 configured (s) |
| --- | ---: | ---: | ---: | ---: |
| pp data | 14 | 0.193 | 0.021 | 0.032 |
| pp photon+jet simulation | 56,000 | 0.230 | 0.213 | 0.491 |
| AuAu data, 0-20% | 62 | 0.332 | 0.021 | 0.031 |
| AuAu photon+jet simulation | 55,997 | 3.364 | 2.944 | 3.162 |
| AuAu inclusive simulation | 55,997 | 4.700 | 3.464 | 3.249 |

The AuAu inclusive median fell from 4.70 to 3.46 seconds with RDF 1 (26% less
processing time), and peak RSS fell from 828 to 715 MiB. pp signal and AuAu signal
showed smaller median reductions of about 7% and 13%; these short, shared-host
measurements do not establish precise production speedups. The data cases have
only 14 and 62 events and primarily test overhead and numerical compatibility.

Peak RSS is the whole ROOT process high-water mark across four repetitions,
including loaded libraries and allocator retention. Wall time includes ROOT
startup, all four repetitions, setup and output writing. Neither includes the
one-time ACLiC build, which completed before the checkpoint and timed runs.

| Sample | Classic MiB | RDF 1 MiB | RDF 2 MiB | Classic wall (s) | RDF 1 wall (s) | RDF 2 wall (s) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| pp data | 650 | 652 | 652 | 7.69 | 7.03 | 7.14 |
| pp photon+jet simulation | 663 | 660 | 662 | 8.14 | 8.49 | 10.40 |
| AuAu data, 0-20% | 650 | 650 | 652 | 9.10 | 6.18 | 5.98 |
| AuAu photon+jet simulation | 715 | 731 | 733 | 21.44 | 18.32 | 19.68 |
| AuAu inclusive simulation | 828 | 715 | 713 | 28.78 | 20.62 | 21.63 |

**The two-worker results are not a scaling test.** Inspection found exactly one
photon TTree cluster in each of the 20 real input parts. This prototype constructs
one dataframe per part and processes parts sequentially. ROOT's parallel tree
processor partitions work by clusters, so this layout gives each dataframe only
one cluster to process. The absence of a consistent two-worker gain cannot be
used to judge an RDF graph spanning many input files. See the
[cluster inspection](../../.analysis-context/rdf-evaluation-2026-09-14/photon-clusters.json)
and [ROOT TTreeProcessorMT documentation](https://root.cern.ch/doc/v632/classROOT_1_1TTreeProcessorMT.html).
The same limitation means this evaluation has not exercised simultaneous photon
processing across multiple populated worker slots; that remains necessary before
enabling parallel production processing.

An initial diagnostic attempt also exposed a separate threading cost: enabling
global IMT made the existing serial side-tree GetEntry readers much slower. The
AuAu signal two-worker loops took roughly 73-82 seconds. Keeping branch-level IMT
off for events, truthPhotons, recoTruthLinks and truthJets brought the corrected
four-part check to 5.46 seconds, and the final warmed median to 3.16 seconds.
Only the benchmark wrapper changed. ROOT documents per-tree control in its
[parallel branch-reading example](https://root.cern/doc/v632/imt001__parBranchProcessing_8C_source.html).
This controlled code change supports the overhead explanation; the exact timing
ratio is not a production estimate.

**Correctness checks passed for the declared output subset.** Seven single-part
cases ran with all three backend settings: real pp data, pp nominal signal with
response smearing, AuAu data, AuAu signal with explicit links, AuAu inclusive
with the truth-jet sample window, and two deliberately difficult matching fixtures.
The final version passed 42 comparisons against the current production references
and the matched loop. All 60 four-part output comparisons also passed, covering
four repetitions of five samples with three backend settings.

The checked subset contains 17 reconstructed histograms, the truth spectrum,
four weighted efficiencies and flag QA; signal adds three response histograms
and RooUnfoldResponse. Benchmark counters are checked too. Contents, errors,
axes, efficiency passed/total histograms and statistic settings, and all four
RooUnfoldResponse component histograms are compared. Single-part single-thread
values must match exactly. Multithread-configured and four-part RDF reductions
allow a scaled 1e-12 tolerance, with an absolute floor of 1e-12; axes and integer
counters remain exact. The maximum observed scaled bin/error difference was
1.09e-14. General histogram statistics/entry counts are not exhaustively compared;
the fixture response entry count is checked explicitly.

The fixtures include interleaved photon rows, truth without a reconstructed
candidate, unmatched candidates, and multiple candidates for one truth photon.
A tight-only candidate and a separate isolated-only candidate must not produce
a combined pass. Independent weighted checks require a truth denominator of 10,
a combined numerator of 5, a reconstruction numerator of 7, and two response
fills for the two accepted candidates. Both barcode and event-local link-index
matching pass these checks.

The implementation still needs explicit association work:

1. Load the event/truth/link/jet side tables using the shared helpers.
2. Build photon-to-event/truth associations from identity columns.
3. Let RDF read the photon payload, apply shared selections and book the 17
   histograms in one photon pass; collect truth flags and response candidates.
4. Merge flags and run an explicit truth loop, including unmatched truth.
   Preserve candidate order for deterministic response smearing.

`b32c0eb:efficiencytool/photonjet/benchmarks/rdataframe/BenchmarkPhotonJet.C` implements both backends;
`b32c0eb:efficiencytool/photonjet/benchmarks/rdataframe/RdfPhotonColumns.h` validates the 53-field schema and projects
33 fields needed by the shared selection. It avoids retaining full photon
records but adds a second identity pass and a typed column mapping. The mapping,
association indices, slot accumulators and stable response ordering remain code
that must be understood and maintained. This is the main clarity tradeoff.

The measurements used ROOT 6.32.06 and Python 3.13.0 on
`sphnxuser06.sdcc.bnl.gov`, with at most two configured workers and no CPU pinning.
Backends ran in separate sequential processes, reversing their order on
alternating samples. Filesystem caches were not flushed. Only one process per
sample/backend was measured, with three warmed repetitions. The first run is
reported separately below; warm ranges expose substantial variability in some
cases. All real performance inputs contain four adjacent parts (0-3, except
AuAu data 11650-11653). Configs, input identities and exact subprocess commands
are in the local evidence.

| Sample | Backend | First processing (s) | Warm processing range (s) |
| --- | --- | ---: | ---: |
| pp data | Classic | 1.269 | 0.156-0.195 |
| pp data | RDF 1 | 0.850 | 0.020-0.024 |
| pp data | RDF 2 configured | 0.204 | 0.031-0.032 |
| pp photon+jet simulation | Classic | 1.337 | 0.219-0.234 |
| pp photon+jet simulation | RDF 1 | 0.370 | 0.212-0.214 |
| pp photon+jet simulation | RDF 2 configured | 2.419 | 0.232-0.885 |
| AuAu data, 0-20% | Classic | 1.825 | 0.329-0.335 |
| AuAu data, 0-20% | RDF 1 | 0.398 | 0.021-0.028 |
| AuAu data, 0-20% | RDF 2 configured | 0.192 | 0.031-0.040 |
| AuAu photon+jet simulation | Classic | 3.367 | 3.128-4.736 |
| AuAu photon+jet simulation | RDF 1 | 3.353 | 2.941-3.000 |
| AuAu photon+jet simulation | RDF 2 configured | 4.588 | 2.586-3.627 |
| AuAu inclusive simulation | Classic | 5.701 | 4.071-4.759 |
| AuAu inclusive simulation | RDF 1 | 4.082 | 3.396-3.570 |
| AuAu inclusive simulation | RDF 2 configured | 4.746 | 3.101-3.306 |

The commands executed from the repository root, after preparing the session-local
inputs and compiling RunBench.C with ACLiC, were:

```bash
source /sphenix/u/shuhang98/setup.sh
python efficiencytool/photonjet/benchmarks/rdataframe/evaluate.py smoke --attempt 2
python efficiencytool/photonjet/benchmarks/rdataframe/evaluate.py compare-smoke --attempt 2
python efficiencytool/photonjet/benchmarks/rdataframe/evaluate.py benchmark --attempt 2
python efficiencytool/photonjet/benchmarks/rdataframe/evaluate.py compare-benchmark --attempt 2
```

The driver preloads RooUnfold and yaml-cpp; the benchmark parses YAML without
reloading its symlinked library inside the compiled function. A development
loader crash, an initial string-column mapping error and an output-close probe
failure are retained in the diagnostic logs; those were resolved in the isolated
prototype. The earlier performance attempt and its source/library snapshot are
also retained. Use a fresh attempt number for another run. The harness relies on
this session's prepared /tmp configs, fixtures and refactor reference outputs;
`prepare` is not a portable installer or a step to rerun over existing evidence.

[Evaluation summary](../../.analysis-context/rdf-evaluation-2026-09-14/evaluation-summary.json),
[smoke comparisons](../../.analysis-context/rdf-evaluation-2026-09-14/smoke-2-comparison.json),
[benchmark comparisons](../../.analysis-context/rdf-evaluation-2026-09-14/benchmark-2-comparison.json),
[timing records](../../.analysis-context/rdf-evaluation-2026-09-14/benchmark-2-timing-summary.json),
[exact benchmark commands](../../.analysis-context/rdf-evaluation-2026-09-14/benchmark-2-runs.json),
and [source preservation check](../../.analysis-context/rdf-evaluation-2026-09-14/production-preservation.json)
are local ignored evidence. Checkpoint `2026-09-14-rdf-final-validation` froze the
corrected source and compiled library before execution and declares all 81 ROOT
outputs plus five result manifests. Coverage remains partial: real inputs use
size/mtime identities, not full-content hashes; full production, larger data,
other settings, upstream corrections, and actual multi-cluster concurrency are
outside this evaluation. Older attempts retain their original snapshots.

Production makers, shared policies, existing analysis outputs and jobs were not
changed. A future RDF migration should first demonstrate simpler code for a
specific histogram task, then validate a multi-file graph and matching/response
behavior under actual concurrent execution. The current reader/helper design
remains the production recommendation from this evaluation.
