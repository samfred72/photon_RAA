# PPG12-2: simplify the photonjet maker with direct C++ loops

**Status:** implemented and validated on 2026-09-15; shipping code is `1e35f00`.
The user authorized implementation after reviewing the RecoEff-style loops and
centrality × eta booking design. All 102 real-input comparisons passed at `26ec149`.
After retirement, 35 fixtures, the documented ROOT invocation and the one-CPU
Condor dry run passed at `1e35f00`; no jobs were submitted. See [the implementation report](cpp-validation.md).
The proposal and planning history below are preserved as the agreed design and acceptance criteria.

## Objective and baseline

Make the analysis easy to read and change using ordinary C++ records, an explicit
event loop and direct ROOT histogram filling. Read the original PhotonJetTrees_v1
parts without a required conversion/cache stage. Preserve the accepted physics,
output contract and checked batch/merge/yield behavior.

The preserved RDF implementation/report baseline is `PPG12-2-rdf-histogram-maker` at
`3ca0014cac22329d36a2672dd2468cdd51d40547`. Its scientific code was validated at
`5fff44f6e43aa9f8114a0dc68909a23052cff0f4`; see [the validation report](rdf-validation.md).
The user-selected structural reference is
[RecoEffCalculator_TTreeReader.C](../../RecoEffCalculator_TTreeReader.C): explicit
setup, histogram booking, event/reco/truth loops, direct fills and final writing.
The original four files in [tests/reference/](../tests/reference/) remain the
adapter's implementation/numerical starting point. Implementation also froze
Config/IO there, bringing the reference to six files so it can run independently
of the new reader/types. These copies preserve the scalar numerical/title contract. The RDF implementation supplies
validated behavior and reader checks to carry forward. Its earlier numerical
success does not establish that its architecture met the readability goal.

These references have distinct roles. RecoEffCalculator guides the arrangement
of the code; the existing photonjet references define its input/physics/output
contract. RecoEffCalculator reads a configured slimtree TChain and includes
additional vertex-scan, timing, tower, jet and diagnostic features. The adapter
continues to read the separate PhotonJetTrees_v1 event/object/association trees
and produce its agreed output inventory. Borrowing the layout does not import
those additional branches, cuts, normalization choices or diagnostics.

The older maker/reader/selection/weights total 1,197 lines; the six RDF C++ files
are 1,591 lines, excluding shared config/I/O and tests in both counts. The RDF
version also needs preparation scripts. These are descriptive baselines,
including comments and blank lines, not a reason to compress readable code.

## Proposed structure

### What to borrow from RecoEffCalculator

The inspected reference has 3,193 lines at plan baseline `2de49f0`. Much of its
length comes from inline configuration/reader setup, histogram declarations and
booking, and its wider diagnostic inventory. Keep its visible analysis sequence
while giving that setup and repeated formulas clear homes.

| Reference pattern | Planned adaptation |
| --- | --- |
| Setup followed by typed ROOT readers (reader block starts at line 697) | Keep configuration and branch/schema work in the shared config and dedicated reader. |
| Named histogram families, per-eta arrays and centralized booking (around lines 917–1552) | A typed `HistogramSet` per centrality × eta cell, with named `qa`, `reco`, `truth` and `response` groups; book every cell before processing. |
| Explicit event loop and reco loop (lines 1582 and 2195) | Keep the actual loops, early rejection and data/MC control flow visible in the maker. |
| Direct response and efficiency fills (lines 3014 and 3116) | Keep `Fill`/`FillWeighted` beside their controlling decisions in the maker. |
| A final write section (line 3156 onward) | End with the adapter's existing checked metadata, close and publication contract. |

The main maker may be a few hundred readable lines. It should not become a tiny
entry point that delegates the whole analysis to `ProcessEvent`, `FillReco` or
`FillAll` routines. Extract repeated predicates/calculations, bookkeeping and
input setup; keep the order of operations and histogram destinations visible.

### File responsibilities

Use four analysis components plus the two existing shared helpers. All six live
under `histmakers/`; retain the current ROOT macro invocation style.

| File | Responsibility |
| --- | --- |
| `PhotonJetHistMaker.C` | Configure one job, book histograms, read each part, run the visible event/reco/truth loops with direct ROOT fills, and publish completed output. |
| `PhotonJetReader.h` | Small event/photon/truth records; checked branch binding, per-part loading, event grouping and associations. |
| `PhotonJetPhysics.h` | Named selection/classification predicates, sample/vertex/trigger weights, truth matching decisions and keyed response calculations; no histogram mutation. |
| `PhotonJetHistograms.h` | Typed histogram groups, centrality × eta booking, ownership, names and writing; the small ROOT-specific response merge finalizer. Physics-controlled fills stay in the maker. |
| `PhotonJetConfig.h` | The existing configuration model and validation, allowing multiple centrality/eta bins and exposing their resolved layout. |
| `PhotonJetIO.h` | Original-part lists and identities, source fingerprints, metadata, output paths and checked completion/publication. |

The maker should visibly follow this sequence:

```text
load configuration, validate the input list, and book histograms
for each original part, read and validate its event/object rows
  for each event, including events with no reco photons
    count the event once, select its centrality bin and compute its event weight
    classify reco photons and find their eta bins; fill the corresponding cells
    for each fiducial truth photon, find its eta bin
      inspect its accepted matched reco candidates in that cell
      fill truth and conditional efficiencies once
      fill the response for every qualifying matched candidate
    fill unmatched reco templates
write, check and publish the completed output generation
```

Physics functions return ordinary records and decisions. The maker uses those
decisions in explicit `if` blocks and calls ROOT `Fill`, `FillWeighted` and
response `Fill` directly. `PhotonJetHistograms.h` owns and books the objects and
writes them; it does not hide selection-to-histogram routing inside methods.

Keep each cell's histogram groups shallow and concrete: `h.qa`, `h.reco`,
`h.truth`, `h.response`. Use a centrality × eta array of these typed sets and a
fixed four-element ABCD array within each set. Keep job-level QA outside the
array. Use ordinary `Event`, `Photon`, `TruthPhoton`, candidate-decision and
truth-match records instead of several parallel maps carrying flags for the
same object. Runtime histogram registries and strings selecting fill methods
are unnecessary.

For example, the reco section should read like this illustrative excerpt
(the full selection and output contract is specified below):

```cpp
// icent was selected once in the event block.
for (const auto &photon : event.photons) {
    const auto candidate = SelectPhoton(photon, event_context, cuts);
    if (!candidate.accepted) continue;
    const int ieta = candidate.eta_bin;
    auto &h = histograms[icent][ieta];
    const auto &d = candidate.decision;
    const double photon_weight = candidate.weight;

    h.reco.all->Fill(d.et, photon_weight);
    if (d.common) h.reco.common->Fill(d.et, photon_weight);
    if (d.tight) h.reco.tight->Fill(d.et, photon_weight);
    if (d.region >= 0) h.reco.abcd[d.region]->Fill(d.et, photon_weight);
    candidates.push_back(candidate);
}
```

Truth/efficiency and response blocks follow the same style. Keep `event_weight`,
`photon_weight` and `response_weight` distinct local values so corrections cannot
accumulate accidentally between candidates. A histogram addition has two natural
edit sites: its member/booking in the histogram header and its direct fill in the
maker. This revises the initial plan's proposal to put the fills in that header.

Keep branch-name strings at the ROOT reader boundary and histogram names at
booking/writing. Selection code should not require string-named intermediate
columns, parallel mask/value vectors or generic execution callbacks. A cut
change should be visible in its physics function.

### Flexible histogram booking for AuAu

Use ordinary nested vectors: `histograms[centrality][eta]`. Each `HistogramSet`
owns that cell's reco/ABCD spectra, photon QA, truth spectra, efficiencies and,
for signal, response objects. A single `BookHistogramSet(config, bin)` defines
this inventory. `BookHistograms` applies it over the configured layout:

```cpp
using HistogramGrid = std::vector<std::vector<HistogramSet>>;

HistogramGrid BookHistograms(const PJ::Cuts &config, const BinLayout &bins) {
    HistogramGrid histograms(bins.nCentrality());
    for (int icent = 0; icent < bins.nCentrality(); ++icent) {
        auto &row = histograms[icent];
        row.reserve(bins.nEta());
        for (int ieta = 0; ieta < bins.nEta(); ++ieta)
            row.push_back(BookHistogramSet(config, bins.cell(icent, ieta)));
    }
    return histograms;
}
```

The small bin record contains indices, bounds and boundary policy. Histogram
sets own detached ROOT objects exclusively, can be moved, and cannot be copied
or share pointers between cells. Keep creation, `Sumw2`, efficiency settings,
axes, naming and writing in the histogram header. Adding an observable changes one cell's typed
inventory and one visible fill block; all cells receive it through the booker.
No general N-dimensional histogram framework is needed.

**Configuration and routing**

- Read eta edges from `analysis.eta_bins` and AuAu centrality edges from
  `photonjet.centrality_bins`. For example, `[0, 20, 50, 80]` books three
  centrality rows. Dimensions come from the edge counts. The present config
  validator requires exactly two edges for each; remove that restriction while
  retaining at least two finite, strictly increasing edges and centrality bounds
  in `[0,100]`.
- pp has one inclusive centrality slot, applies no centrality selection and
  still requires no configured centrality edges. Each existing single-class AuAu
  config is also a one-row case.
  Keep the shipped configs unchanged for migration comparisons; a multi-bin
  fixture exercises the expanded configuration and processing path.
- Select centrality once per event using `[low, high)`, rejecting values outside
  the configured union or nonfinite values. Shared centrality edges belong to
  the higher bin. Do not retain a hardcoded first-class filter. Select reco/truth
  eta bins explicitly: keep the current strict outer acceptance
  `first_edge < eta < last_edge`; new interior edges belong to the higher eta
  bin. Resolve these rules in small named helpers used by selection and metadata.
- Read each part once and classify each object once. Keep the existing validation
  order, including checks before acceptance cuts. Retain the selected eta index
  with each candidate; the visible fills select `histograms[icent][ieta]`.
  Matching, truth denominators, conditional efficiencies and response fills are
  evaluated for that same cell. A reco candidate associated to truth in another
  eta cell follows the existing outside-fiducial/unmatched policy for its own
  cell. Do not count it as a match in both cells. Centrality or eta indices do
  not enter the RNG key; preserve original candidate identity and draws.
- The shipped AuAu configs use thresholds from the tree, including their
  centrality dependence. Booking does not encode cuts or change those thresholds.
  Filling several classes is one event loop, not repeated jobs inside the maker.

**Accounting, names and downstream compatibility**

Keep the seven existing job-level QA objects, input-part coverage and source
counts outside the grid. Fill event counters once, including zero-reco events;
selected-event QA covers the configured centrality union. Global object cutflow
counts each object once at its applicable stage. Cell QA contains the two existing
photon isolation/score distributions. Record selected event counts per centrality
in metadata once per event, independently of the number of eta cells. These
counts describe selection; they do not replace the original-input coverage ledger.

For a one-cell layout, preserve all 40 main and four signal-response objects,
including the exact legacy `_0` and unsuffixed QA keys, axes and titles. For a
multi-cell layout, one naming helper assigns every cell object an explicit
`_cent{icent}_eta{ieta}` suffix from its observable base name: for example,
`h_all_cluster_cent0_eta0` and `eff_reco_cent0_eta0`. Multi-cell titles include
centrality and eta bounds. Store the resolved bounds and boundary policy in
versioned layout metadata in both outputs. Checkers and mergers validate identical layouts, merge each cell
and apply ROOT merge corrections per cell. No duplicate global QA or metadata
is produced by the booking loop.

The direct maker and checked chunk/merge path must exercise multi-bin output
before refactor completion. Yield, MBD injection and plotting currently assume
the legacy layout; they must reject unsupported multi-bin inputs clearly rather
than silently selecting the first cell. A later AuAu production task can add
explicit cell selection and the required class-specific normalization inputs.
This plan supplies working, validated multi-bin booking/filling/merging without
claiming that future AuAu yield normalization is already available.

### Reader and memory model

- Load one original part at a time. Keep event/reco/truth rows and their grouping
  in that part's data object; event views can reference those rows without
  copying all event metadata into every photon.
- Preserve original row order, source entries and within-event candidate/truth
  indices. Keep full event identity `(source_file_index, event_id_hi, event_id_lo)`;
  the older reader's assumption that high event-ID bits are constant is not an
  acceptable shortcut.
- Transfer the relevant checks from `rdf/InputSchema.h` and `rdf/PrepareInputs.C`:
  required/optional branch types, duplicate/orphan identities, agreement of
  repeated event fields, association bounds and linked-object identity. Check
  associations before applying event cuts. Preserve explicit absence of optional
  inputs and reject requested missing links.
- Stream the large link and truth-jet trees into the needed association/leading-jet
  summaries. Avoid retaining all those rows or allocating release-sized vectors.
- Resolve the documented pp/AuAu producer input positions into named required
  shower-shape fields at the reader boundary, without cuts or calibration there.
  Physics functions should not repeatedly decode a positional input array.
- Audit each retained field against physics use or source validation. Remove
  redundant stored copies after their required consistency checks. Zero-reco
  events, empty parts, raw sentinel values and their existing selection semantics
  must survive the change.

## Physics and output invariants

The two numerical references serve different purposes:

1. The frozen older maker establishes the full output contract with resolution
   smearing disabled.
2. The validated RDF outputs and candidate audits establish the accepted keyed
   smearing realization and the strengthened identity/validation behavior.

Retain these details explicitly during extraction:

- Original sample-map indices, sample boundaries, vertex weighting and producer
  weight sentinels. Chunk composition never defines MC normalization.
- Run, trigger, vertex, centrality, skim-floor, isolation and shower-shape/BDT
  selections, including stored-flag checks and exact cut boundaries.
- Calibration/nonlinearity affect selection; extra resolution affects only the
  response, with width `SigmaExtraFrac(truth_pt) * truth_pt`.
- Keep RNG version `fnv1a64-splitmix64-mixmax17-gaus-v1` and its exact 64-bit byte
  encoding/engine. The key uses the same canonical original part identity and
  original candidate index before filtering. Readable structs must not change
  the draw. Do not restore the older job-order `TRandom3` stream.
- Each fiducial truth photon contributes once to each applicable efficiency.
  Conditional ID and combined efficiency require one candidate passing both
  tight ID and isolation. Multiple accepted reco candidates may each contribute
  to the response; no Miss/Fake entries are introduced.
- Preserve all 40 main physics/QA objects and four signal response objects for
  existing one-cell configs, plus their metadata, axes, flow bins, errors,
  statistics and weighted-efficiency settings. Carry the same per-cell inventory
  into multi-bin layouts. Retain empty conversion efficiency and existing
  truth/vertex/MBD placeholders.
- Direct ROOT filling removes the RDF worker-result adapter. Checked merging
  still needs neutral TEfficiency sample weight and response constructor-entry
  handling exactly once per merged sample. Keep that small ROOT-specific helper
  in `PhotonJetHistograms.h`, with no RDF dependency.

MBD/scaler inputs and AuAu final normalization retain their existing external-data
requirements. Keep existing physics constants, YAML selections and bin edges
unchanged. The explicit extension is accepting multiple centrality/eta intervals
with the routing and versioned layout above; it does not change those external
normalization requirements.

## Workflow changes

Retain the existing user-facing sequence with direct original-part input:

```text
chunks -> local or submit -> status -> merge -> check -> yield
```

The proposed macro interface is the familiar four-argument entry point:

```cpp
PhotonJetHistMaker(config, product, chunk_list = "", chunk_tag = "")
```

An empty list uses the configured canonical master list. Normal workers use
sealed indexed lists and the job plan. Direct invocation also validates original
indices, identities, dependencies and complete processing before publication.

| Current component | Planned change |
| --- | --- |
| `scripts/prepared.py` | Retain its small config/path/list/digest utilities as `scripts/inputs.py`; remove prepared-store and manifest machinery. |
| `scripts/prepare_inputs.py`, `rdf/PrepareInputs.C`, `rdf/InputSchema.h` | Move required raw-reading checks into the reader; retire conversion code after acceptance. |
| `scripts/make_chunks.py` | Write indexed original ROOT lists and `jobs.json` format 3, with config/master hashes, canonical coverage and source path/UUID/size/digest records. No prepared manifests. |
| `scripts/workflow.py` | Invoke the direct maker; keep checked worker, merge, status and pp yield operations. Replace RDF execution fields with serial event/part accounting. |
| `scripts/CheckChunks.C` | Use `PhotonJetIO.h` completion checks and enforce exact assigned original coverage under the new plan. |
| `oneforall_photonjet.sh`, Condor worker/submit files | Remove the preparation stage and pass one CPU per worker. Preserve explicit path overrides, logging and failure propagation. |
| `histmakers/InjectMbdEff.C`, yield/plot consumers | Keep checked one-cell integration and reject unsupported multi-bin layouts explicitly. Future AuAu cell selection/normalization is separate. |

Use backend identifier `photonjet-cpp-v1` and an explicit original-tree schema
identifier. Retain the RNG version. Bind the resolved centrality/eta layout to
the job plan and completion records; reject layout mismatches before merge. New
workers/checkers must reject incompatible RDF/prepared job plans and completion
records, so an old successful chunk cannot silently satisfy a new job. Do not add a permanent selectable-backend framework.

Keep the current original release label and product/part identity construction,
including directory-alias normalization. Dropping prepared files does not permit
weaker source fingerprints. Source inspection/hashing belongs in normal planning
and worker checks; measure that cost rather than hiding it in a new preparation
step or introducing another persisted cache.

Each job processes serially; Condor supplies parallelism across jobs. Retire RDF
slot/cluster controls. An obsolete preparation request or a requested worker
count above one should produce a clear migration error, rather than silently
ignoring the user's setting.

Keep exact disjoint coverage and generation-bound main/response markers, dependency
rechecks, path-collision and MBD self-import checks. Stage all products/MBD work
before publishing. Processing failures preserve the prior generation; an
interruption between publication renames leaves no valid completion marker.
Yield retains the full-coverage requirement and explicit bounded-validation
`--allow-subset` option.

## Implementation sequence and completion gates

### 1. Preserve references and make a small structural example

Start a separate implementation branch, proposed name
`PPG12-2-simplify-histogram-maker`, from the reviewed plan commit. Keep the RDF
baseline commit available. Verify the saved input/result hashes before reuse;
recreate missing scratch artifacts in a new checkpoint if necessary.

Draft the sectioned maker using RecoEffCalculator as the visual reference:
configuration, booking, event/reco/truth loops with direct fills, and publication.
Show the ordinary records, typed cell ownership and centrality × eta booker
alongside a representative reco/truth block. Review a cut change, a histogram
addition and adding a centrality class by configuration against the readability
criteria below before migrating the full inventory. This is an early structural
check, not another production backend.

**Gate:** a maintainer can see each representative cut decision and its ROOT fill
together in the maker, with named formulas and booking easy to locate. No RDF
columns, generated dispatch or whole-analysis fill callbacks are needed. The
booker supports one-cell and multi-cell layouts without duplicating observables.

### 2. Implement the direct reader and complete no-smearing maker

Start from the older photonjet loop, arrange it in the RecoEffCalculator style
and extract only the defined reader/formula/booking/I/O responsibilities. Carry
forward the stronger raw schema/identity checks and bounded link/jet handling.
Fill the complete reco, truth, efficiency and QA inventory using one part-local
event loop. Implement general edge validation, cell routing and centralized
booking together; exercise three centrality rows × two eta columns as well as
the legacy one-cell case.

Reuse the raw-input and physics fixtures, converting prepared-file assertions
into direct-reader assertions where appropriate. Compare all six original
pp/AuAu data/signal/inclusive cases against their frozen no-smearing outputs.

**Gate:** every required object and raw identity is accounted for; no-smearing
comparisons pass the declared exact/tolerance rules, including empty and malformed
input cases. Multi-cell counts, names, boundaries and independent-cell ownership
pass their fixtures. Normal workflow entry points remain unchanged during this
stage.

### 3. Complete response, keyed RNG and ROOT merge semantics

Extract the accepted RNG/response functions into ordinary C++ physics helpers.
Verify golden seeds/draws, fixed-Gaussian response behavior and multiple-candidate
semantics. Exercise direct weighted-efficiency and response filling, then compare
merged partitions to one job over the same inputs, for both one-cell and multi-cell
layouts. Apply weighted-efficiency and response merge fixes independently to each
cell while retaining one job-level accounting record.

Generate older-reference outputs in a separate ROOT process from the new maker;
both may use the `PJ` namespace and need not coexist in one Cling interpreter.
Use the saved RDF snapshots/audits or its preserved checkout for full-smearing
comparisons, without adding a second active implementation to the new tree.

**Gate:** exact candidate seed/Gaussian/reco/truth/weight agreement with the accepted
RDF realization; complete response/efficiency comparisons and merged statistics
pass. The 100,000-draw distribution and fixed-vector tests remain satisfied.

### 4. Migrate the normal workflow

Implement the indexed original-input job plan and update worker/checker/merge/yield
calls together. Keep the backend-independent output safeguards in the existing
I/O and workflow components. Exercise all eight final workflow scenarios through
the direct maker, including symlinked output directories and processing failures.
Carry layout metadata through chunks and merges, with clear rejection in consumers
that still support only the legacy one-cell layout.

**Gate:** local chunk runs, checked merge/MBD, positive finite pp yield and MC
closure pass from original ROOT inputs with no preparation step. A real Condor
dry run requests one CPU and passes the correct arguments; it submits no jobs.
Old plans/chunks fail clearly, and partial/extra coverage cannot reach yield.

### 5. Run final acceptance, remove RDF production code and document the result

Run the matrix below with clean committed code and fresh checkpoint IDs. After
parity is established, remove unused RDF/preparation code and imports, update
normal documentation and test names, and retain the frozen older reference only
for regression. Historical RDF implementation/evidence remains accessible by its
Git revision and reports. Do not delete existing cached datasets as part of this
code refactor.

Repeat affected checks after the final cleanup so the accepted revision is the
actual shipping structure. Record the maintained file/line inventory, readability
review and timing/memory measurements alongside the numerical results.

**Gate:** one production maker; all numerical/workflow checks pass on the final
revision; the complete maintained code surface and user workflow are simpler.

## Acceptance and measurement matrix

| Area | Required evidence |
| --- | --- |
| Reader | Zero-reco events, interleaved rows, repeated low event IDs with distinct high bits/parts, exact associations, empty parts, missing/wrong-type branches, duplicate/orphan IDs, corrupt inputs and failure preservation. |
| Physics | Every existing meaningful selection/weight/efficiency/response fixture. Translate prepared-only failures to the raw boundary; discard tests solely for retired cache/cluster mechanics. |
| Numerical contract | Exact object inventories/types, axes/labels, integer counters and entries. Weighted contents/errors/Sumw2/moments within `1e-12 * max(1, abs(reference), abs(result))`, including every flow bin, efficiency setting and RooUnfold component. |
| Shipped configs | All six configs and all three products, no-smearing against the older reference and configured smearing against validated RDF behavior. |
| Histogram grid | Legacy one-cell keys/contents unchanged; a three-centrality × two-eta fixture has a complete, independently owned inventory in every cell. Check finite/ordered edges, shared/exterior boundaries, nonfinite/out-of-range inputs, pp inclusive slot, empty cells, unique names/titles and once-only source/event counts. Truth/reco cross-eta cases exercise the declared matching policy. |
| Cell numerics | Each centrality cell agrees with an equivalent independent single-class run. Eta-cell comparisons use the declared interior-edge policy, with explicit boundary expectations. Check spectra, truth denominators, conditional efficiencies, response components and keyed draws; preserve original candidate indices even when bins are inserted. Multi-bin checked merges match one run, and layout mismatches/unsupported consumers reject clearly. |
| Partition independence | Original file reversal, changed chunk boundaries, repeated runs and path aliases. Complete merged outputs agree with one direct run; candidate keyed draws remain exact. RDF thread/repacking checks are retired with those features. |
| Workflow | Coverage/version/dependency rejections; MBD checks; one-CPU Condor dry run; finite pp yield/closure; pre-publication preservation and interrupted-publication rejection. |
| Resources | Same bounded real parts as RDF acceptance: pp data 0–199, AuAu data 11650–11849; pp signal 0/715/1429, pp inclusive 0/715/2858, AuAu signal 0/718/840, AuAu inclusive 0/718/2150. Measure loading/hashing, processing, whole-job time and peak RSS separately. Also record booking memory for one and six cells; histogram storage should scale with the centrality × eta cell count without duplicating input rows or rereading parts. |

Use the previous 412-part sample and the 471 pp/1,193 AuAu response-candidate
audits as concrete acceptance anchors after checking their identities. Record
first and repeated calls with the cache conditions stated. Compare to the older
direct maker and the existing one-worker RDF measurements; timings collected on
different occasions have environmental limits.

The direct version trades RDF's measured within-job speedup and compact prepared
I/O for a smaller workflow and easier physics edits. Original ROOT data will be
read again for each variation. Investigate avoidable repeated scans or excessive
memory in the measured direct implementation; do not impose an invented speedup
requirement or claim full-release throughput from this bounded sample.

## Readability acceptance

Numerical success alone is insufficient. The final review must demonstrate:

1. **A cut change:** one physics function and its meaningful regression fixture;
   no new reader/column/mask plumbing for an already available quantity.
2. **A new reco histogram:** its typed member/booking in `PhotonJetHistograms.h`
   and its direct fill beside the appropriate decision in `PhotonJetHistMaker.C`,
   with no graph definition or generic dispatch registry.
3. **A new centrality class:** change the bin definitions only; the same booking
   loop creates every spectrum, efficiency and response for the new row. No new
   per-observable arrays, fill loops or copied analysis blocks are required.
4. **A traceable event:** the maker visibly presents setup/booking, the event and
   object loops, truth/response/efficiency fills and final writing. Follow weights
   and decisions to named formulas; the main physics sequence stays in that file.
5. **One ownership model:** one active maker, one set of domain records, one
   configuration model, and one checked completion/publication contract.
6. **Actual reduction:** removal of the preparation/cache stage and RDF-specific
   intermediates/adapters from production. Compare all maintained C++ and Python
   files, including shared I/O growth. Report code moved into helpers separately
   from code genuinely removed; do not count formatting compression as progress.

## Historical planning deliverables and next action

This document, a README pointer and the root/photonjet handoffs are the deliverables
for the current request. Validation at this stage is document/source consistency
and link/whitespace review. No new physics run or implementation success is claimed.

The next implementation action, after the user chooses to proceed, is step 1.
Bounded numerical work then follows the existing clean-commit/checkpoint contract.
Production publication and full-release jobs are separate from this plan's scratch
acceptance. Historical RDF design and validation records remain evidence for the
implementation that was actually tested.
