# RDataFrame evaluation

**Historical experiment, 2026-09-14.** The benchmark executable files were
retired with the later direct C++ migration. Measurements and limitations remain
in [RESULTS.md](RESULTS.md); this directory no longer provides an active runner.
The description and commands below refer to the experiment as it was performed,
when production makers were unchanged.

The original code is preserved in local Git tree `b32c0eb` at
`efficiencytool/photonjet/benchmarks/rdataframe/{evaluate.py,RunBench.C,BenchmarkPhotonJet.C,RdfPhotonColumns.h}`.
Inspect a file from the repository root with:

```bash
git show b32c0eb:efficiencytool/photonjet/benchmarks/rdataframe/evaluate.py
```

Rerunning requires the complete archived dependencies and checked inputs in a new
isolated directory. See the [current photonjet workflow](../../README.md) for
active production commands.

Compare a classic loop using the existing reader against RDataFrame reading the
original photons TTree directly. Both compute the same ABCD/template histograms,
truth spectrum, weighted reconstruction/isolation/ID/combined efficiencies and
RooUnfold response. Existing helpers supply physics choices. Event/truth lookups
and a final truth loop remain explicit; this is an evaluation of the practical
hybrid design, not a claim that RDF automatically joins the release trees.

Acceptance before timing: identical axes, contents, errors and efficiency
numerators/denominators in single-thread execution against both the matched loop
and current production reference. For multithreaded or four-part RDF histogram reductions, permit
relative 1e-12 floating-point differences (absolute floor 1e-12); no tolerance for
integer event counts, axes or matching decisions. Test truth without candidates
and two candidates whose tight/isolation passes must not be combined.

Time identical work in separate sequential processes, alternating backend order.
Report process wall time/peak RSS and internal processing time separately; JIT and
ROOT startup are part of process wall time. Both benchmark backends use the same
precompiled ACLiC library; its one-time build is excluded. Three warmed runs
follow one initial run within each process. Existing filesystem caches are not
flushed. Input parts and CPU allocation are recorded; no cluster submission.

Serial event/truth/link/jet readers explicitly disable branch-level implicit
multithreading; only the separate RDF photon loop uses worker slots. An earlier
attempt without this setting is preserved as an incomplete diagnostic run.

The runner refuses to overwrite an existing run manifest. Use `--attempt N` to
keep another attempt in a separate output directory. `prepare` is a one-time
step tied to the local refactor reference records; do not rerun it over existing
fixtures. See [RESULTS.md](RESULTS.md) for measured results, exact commands and limits.
