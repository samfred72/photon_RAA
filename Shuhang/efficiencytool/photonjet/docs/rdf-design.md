# Clean photonjet RDataFrame design

**Historical design, 2026-09-14:** the resulting RDF implementation was accepted
and later retired by the direct C++ simplification. The proposal below retains
its original design choices and acceptance criteria; it is not the current plan.
See the [archived RDF contract](rdf-contract.md), [RDF validation](rdf-validation.md)
and [current workflow](../README.md). The corresponding code and executable paths
are preserved in local Git tree `b32c0eb` under `efficiencytool/photonjet/`.

Original design context: The user prioritizes clarity and scalability and explicitly
does not want the existing implementation to dictate the new architecture.
This plan replaces the earlier recommendation to retain the current maker as the
long-term design. The [benchmark results](../benchmarks/rdataframe/RESULTS.md)
remain valid for their measured subset; they did not evaluate this architecture.

**Recommendation:** use one event-oriented native ROOT dataset and one RDF graph
per analysis job. Keep all matching within an event. Express quantities and
selections with named columns, and produce histograms with native RDF actions.
Use the existing maker as a frozen numerical reference during migration.

**Planning assumption:** a reusable generated ROOT dataset is acceptable. An
optional preference question was sent to the user; no answer was received when
this draft was written. The recommendation includes its conversion/storage cost.
This is a proposed preparation stage, not authorization to convert the release.
If the user requires direct release-tree reads only, revise this input boundary
before implementation rather than building two permanent analysis backends.

```mermaid
flowchart LR
    A[Release event, photon, truth and link trees] --> B[Prepare event-based ROOT files]
    B --> C[One RDataFrame over a file list]
    C --> D[Event selection and weights]
    D --> E[Photon selections and event-local truth matching]
    E --> F[Native histogram actions]
    F --> G[Efficiency and response objects, output contract]
    G --> H[Checked merge, MBD import, yield and plotting]
```

**Why the event should be the row.** Each event has zero or more reconstructed
photons and truth photons. Keeping these collections together makes truth
without reconstruction explicit and lets a small function calculate efficiency
flags for that event. No dataset-wide truth map, cross-thread truth accumulator,
or sorting all response candidates is needed. Photon, truth and response columns
are branches of the same event graph, not three unrelated dataframes requiring
joins during histogramming. ROOT supports vector columns, histogram actions and
multi-file dataframe inputs in its [6.32 RDF API](https://root.cern.ch/doc/v632/classROOT_1_1RDataFrame.html).

The release's existing `eventTree` is close to this representation, but lacks the
full shower inputs, truth collections and associations needed by the maker. The
[schema audit](../../../wiki/_reports/photonjet_v1_tree_audit_2026-09-01.md)
and the [frozen reader](../tests/reference/PhotonJetReader.h) define the input facts.
The preparation stage should use `events` as its authoritative event set and
join the other release trees by checked identity. Equal event counts in earlier
`eventTree` audits are not a proof of full-release identity equivalence.

**Input preparation stays separate from physics selection.** Read one original
part at a time, group photons and truth by event, stream the large link and
truth-jet trees, and emit ordinary scalar and `std::vector<T>` TTree branches.
Emit every available event, including empty reconstructed or truth collections.
Keep original within-event candidate order. Reject duplicate event identities,
orphan objects, bad association indices, mismatched vector lengths and missing
required fields. Memory is bounded by one original part, not the release size;
measure the largest parts before making a job-memory claim.

| Column family | Contents |
| --- | --- |
| Identity | Immutable original-part ID, canonical original part/sample-map index, source-file index, event ID hi/lo, source entry, original candidate/truth positions |
| Event | Run and trigger/selection flags, vertex, centrality, original event weight, terminal status, calorimeter energy |
| Reconstructed photons | Raw ET/eta/phi, BDT score and input count, all 14 BDT inputs, native shapes, both isolation cones, stored thresholds/flags, truth barcode/matched flag |
| Truth photons | Raw pT/eta/phi, prompt class, source role, isolation, generator barcode, original order |
| Associations | Original event-local photon-to-truth link index, with -1 unmatched; raw barcodes retained for barcode matching |
| Stitching | Leading truth-jet pT with a presence flag; maximum truth-photon pT over prompt_class 1 or 2 (direct or fragmentation) can be computed from the preserved truth collection |

The configured barcode/link matching choice belongs in a small event-local
analysis helper. Retaining raw barcodes plus explicit link indices avoids
baking one matching policy into the prepared dataset. Record whether link input
was available; a requested unavailable matching mode must fail rather than turn
all candidates into unmatched photons. Data may have empty truth collections.
Required simulation columns and association availability remain product-specific.

Do not apply analysis cuts, sample windows, corrected weights, calibration,
smearing or histogram binning during preparation. Store raw event weights,
including producer sentinel values. Cut and systematic changes should reuse the
same prepared files. The release's own skim and missing information remain
limitations: repacking cannot reconstruct missing MBD quantities or stripped
truth events. Broader jet observables can add their required columns in a later
schema version; the first version covers the full existing histogram maker.

Use a small JSON manifest for schema/packer versions, original-part identities,
input integrity information, and prepared files with event/cluster counts and
original-part coverage. Identity must include original part scope: the current
source-file index and event IDs repeat across parts. Never replace that identity
with output-shard number, filename, `rdfentry_`, slot or job number. Preserve it
through relocation, regrouping and retries. Do not promise identity across an
upstream release rebuild that changes the original identifiers. Trusted source
checksums should be retained when available; size/mtime alone is weaker evidence.

Prepare deterministic groups of complete original parts, keeping each part in
one output shard initially. Provisional tunable targets are about 100k events per
shard and a positive AutoFlush near 10k events; measure compressed size, largest
event size, preparation memory and cluster layout before selecting operational
values. Tests use smaller boundaries to exercise several populated clusters.
Preparation costs one read/write pass and extra storage; reuse across analyses
is the intended payoff, not an already measured saving. A future producer could
emit this schema directly and remove the conversion step.

**The main analysis should read like the physics.** A schematic entry point is:

```cpp
ROOT::RDataFrame input("PhotonJetEvents", preparedFiles);
auto events  = DefineEventPhysics(input, config);
auto chosen  = events.Filter("pass_event", "event selection");
auto photons = DefinePhotonPhysics(chosen, config);
auto truth   = DefineTruthPhysics(photons, config);

auto eventQA = BookEventQA(input, events, chosen, config);
auto reco   = BookRecoHistograms(photons, config);
auto eff    = BookEfficiencyHistograms(truth, config);
auto resp   = BookResponseHistograms(truth, config);

// Trigger only after every action is booked; finalize and write on one thread.
WriteResults(eventQA, reco, eff, resp, config, manifest);
```

These are proposed helper names, not existing APIs. All nodes still represent
events with vector columns. Helpers should be short functions grouped by physics
purpose; small loops over one event's vectors are appropriate for associations.
Avoid reconstructing the old large Photon object merely to call the old loop.
Avoid hidden mutable state in Define functions. No event-level filter may discard
an event solely because it has no accepted reconstructed photon.

| Concern | RDF implementation |
| --- | --- |
| Event selection/QA | Scalar Define/Filter columns and native Count/Sum/Histo actions; distinguish event counts from weighted yields |
| Reconstructed spectra/ABCD | Named vector masks and selected ET/weight vectors; book all/common/tight and the four regions explicitly |
| Signal/notmatch templates | Match against fiducial truth; a nonfiducial association belongs in notmatch, as in the existing definition |
| Efficiency | Truth-sized masks for any accepted reco, any isolated reco, and any single candidate passing tight AND isolation; fill passed/total weighted histograms once per truth |
| Response | Selected matched-candidate vectors, response-only smearing and prior weight; one entry per accepted candidate, including several candidates for one truth |

Build TEfficiency from passed/total results after execution, preserving weighted
mode, Sumw2, kBUniform and confidence settings. Isolation remains conditional on
reconstruction; ID remains conditional on isolation; combined efficiency uses
all fiducial truth. Merge counts rather than averaging efficiencies. ROOT's
[TEfficiency documentation](https://root.cern.ch/doc/v632/classTEfficiency.html)
is the API reference; reproduce the current statistical contract in tests.

Build the response histograms with RDF and finalize RooUnfoldResponse after
execution. Validate all component histograms, errors, entries and flow handling.
The current response has matched Fill calls only: it does not use Miss or Fake,
because efficiency is applied separately downstream. Do not silently add those
operations. A native histogram-based construction must first prove the same
RooUnfold object semantics; a small finalization helper is preferable to shared
mutable ROOT objects inside the event loop.

**Keep the implementation small.** Start under `photonjet/rdf/` with five files;
split a helper only when a clear second responsibility appears:

| Proposed file | Responsibility |
| --- | --- |
| `PrepareInputs.C` | One bounded conversion entry point; checked temporary output and manifest publication |
| `InputSchema.h` | Column/type contract, original identity, release-row association and prepared manifest validation |
| `PhotonJetRDF.C` | Configure the run, construct the graph, book actions, trigger once and publish outputs |
| `Physics.h` | Pure event weights, calibration, selection masks, matching, efficiency flags and response quantities |
| `Histograms.h` | Explicit histogram models/actions, efficiency/response finalization and compatibility object creation |

Keep a single validated configuration model and one source for defaults. Existing
YAML files remain accepted initially; unrelated inherited training/slimtree keys
do not become prerequisites. Small existing Config/IO utilities and canonical
cross-section data can be reused where clear. Rewrite interfaces that force
legacy record conversion or event-loop structure. Runtime thread allocation is
an execution setting, separate from physics choices. There is no requirement for
a generic join engine, custom RDataSource, new query language, dependency injection
framework, or an extra distributed computing platform.

**Scalability comes from graph and input layout.** One RDF instance covers all
prepared files assigned to a job, and all actions are booked before execution.
Check GetNRuns and instrument active slots during validation. Give the inputs
multiple clusters so there is useful work for multiple workers; ROOT partitions
tree work by clusters, as described in
[TTreeProcessorMT](https://root.cern.ch/doc/v632/classROOT_1_1TTreeProcessorMT.html).
The earlier benchmark's one-single-cluster-file-at-a-time design is not retained.

Use existing Condor chunking for distribution. The current submit description
requests one CPU; start with one RDF worker and change request_cpus and RDF threads
together when testing 2/4-worker jobs. Do not automatically use every host core or
nest a second file-processing pool inside RDF. Conversion jobs partition original
parts; analysis jobs partition prepared shards. Each stage records exact disjoint
coverage. Memory during analysis should depend primarily on active event vectors,
ROOT baskets and per-worker histograms; it must be measured on representative
AuAu events and the complete action set.

**Proposed reproducibility improvement:** replace the job-order random stream with
a versioned per-candidate response draw. Key it with the configured seed (42 by
default), original release/product/part identity, original event identity and
original reconstructed-candidate position. Exclude file-list order, derived shard
identity, chunks and worker slots. Use the same underlying draw across resolution
variations when common random numbers are intended.

This changes the random realization relative to the old maker, whose stream
already depends on chunking. It preserves the intended resolution model, not
bitwise equality with old smeared histograms. The RNG policy is a proposed design
change to document before implementation. ROOT 6.32 has a native 64-bit-seeded
TRandomMixMax17 candidate; choose the exact engine and a specified stable hash yielding nonzero 64-bit seeds
after a small verification with fixed reproducibility vectors. Do not rely on unspecified std::hash or truncate the
identity to a 32-bit seed. Exact candidate draws should survive thread/file/chunk
reordering, while floating histogram reductions may differ by roundoff.

**Preserve the full external contract with a small output adapter.** Internal RDF
names and functions can change freely. Initially retain the ROOT filenames,
object names/types/axes and semantics consumed by
[CalculatePhotonYield.C](../../CalculatePhotonYield.C) and the photonjet plotters.
The [frozen maker](../tests/reference/PhotonJetHistMaker.C) books the following complete
inventory, beyond the subset tested by the RDF benchmark:

| Output family | Existing contract |
| --- | --- |
| Reconstructed spectra (17) | all/common/tight, four ABCD, signal all/tight/four ABCD, four notmatch ABCD; eta suffix 0 |
| Truth/correction spectra (9) | truth, novtx, vertexcut, vertexcut_mbd_cut, north_cut, south_cut, only_north, only_south, neither |
| Efficiencies (5) | reco, iso, id, all, converts |
| QA (9) | cutflow, flagcheck, vertex_z, event_weight_log10, centrality, run_events, iso_vs_et, score_vs_et, auau_threshold_recipe |
| Signal response (4, separate file) | reco/truth response projections, response TH2, RooUnfoldResponse |
| Metadata (4 per output file) | original config, photonjet_provenance, normalized input_manifest, h_pj_input_parts |

The main file contains all 40 histogram/efficiency objects for data, signal and
inclusive products. Some are intentional empty compatibility objects for data;
conversion efficiency is currently unfilled for all products. The novtx spectrum
currently duplicates weighted truth. Vertex/MBD outputs initially represent a
unit placeholder; they are not measured detector efficiencies. Generate those
compatibility objects in the writer rather than inventing RDF calculations for
missing input information. The response file has four response objects and the
metadata, not the full nine QA objects.

Keep strict configuration/schema/run-list/skim-floor/flag checks and preserve
existing final files on preflight or processing failure. Preflight the complete
input manifest before execution. Publish main and response outputs only after
both are successfully finalized and checked. Bind a completion manifest to the
exact main/response generation, invalidate an older marker before replacing either
file, and publish the new marker last. The local merge/yield entry points must
check that marker and its file identities; an unenforced marker provides no
protection. Stage hadd and MBD injection on temporary merged outputs as well,
then validate and publish them. This preserves prior results on processing failure
and prevents the local workflow from accepting a mixed pair after a publication
failure. It is an explicit completion protocol, not an atomic two-file rename.

Retain MBD injection (`b32c0eb:efficiencytool/photonjet/histmakers/InjectMbdEff.C`) after checked merging,
including all seven correction inputs, bin/selection compatibility, empty-source
behavior and provenance. Changing data layout does not resolve missing MBD or
AuAu normalization information. Update the photonjet-local
chunk validator (`b32c0eb:efficiencytool/photonjet/scripts/CheckChunks.C`) for explicit backend/schema/RNG
versions and the actual RDF source inventory: it currently hardcodes the old
maker's filenames. Preserve strict compatibility checks while replacing that
list. Merged manifests should reject duplicate or missing original-part coverage,
not just a wrong chunk count. Normalize from canonical sample metadata, never
from the current chunk's event or file count.

**Implementation sequence and completion criteria:**

1. **Freeze the scientific/output contract and prepare a small dataset.** Capture
   full reference outputs from all six pp/AuAu data/signal/inclusive combinations.
   Implement the event packer and identity checks on fixtures plus representative
   parts. Verify every source event/object/association is represented, no cuts are
   baked in, and deliberately create multiple clusters. Record conversion cost
   and storage before expanding this stage.
2. **Write the readable RDF graph, initially single-threaded.** Implement event
   QA, reconstructed spectra/ABCD, truth flags and all efficiencies; complete the
   full output adapter. A reviewer should be able to locate each selection,
   weight and histogram without tracing a generic framework. Compare the entire
   output inventory with resolution disabled.
3. **Complete response and reproducibility.** Verify histogram-to-RooUnfold
   finalization with fixed Gaussian inputs, then validate the proposed keyed RNG
   and response-only truth-pT width. Preserve multiple-candidate and no-Miss/Fake
   semantics. Check RNG distribution and changed realization separately from
   exact no-smearing reference comparisons.
4. **Demonstrate actual concurrency and partition independence.** Run 1/2/4
   allocated workers over several populated clusters; verify more than one active
   slot, stable per-candidate draws, identical integer counts and declared
   floating tolerances. Reorder files and regroup shards/chunks; merged results
   must equal the same complete input processed together within that tolerance.
5. **Connect the normal workflow and retire duplicate implementations.** Update
   local chunking, worker inputs, provenance and merge checks; test MBD injection
   and a scratch pp yield/unfolding/MC-closure path. Complete single/multithread
   no-smear/full-response comparisons for the affected configs. Once accepted,
   make RDF the normal entry point and retain the old version only as a frozen
   regression reference, not a permanent second selectable engine.

Acceptance covers exact identities/counters and axes; weighted contents, errors,
flow bins, histogram statistics/entries, efficiency passed/total data and response
components. Declare tolerances before comparisons and scale weighted-sum tests
with their accumulation error, not a blanket tolerance for stochastic changes.
Reuse the archived failure and physics fixtures
(`b32c0eb:efficiencytool/photonjet/tests/test_histmakers.py`), adding
zero-reco truth, interleaved rows, repeated event IDs in different original parts,
multiple matches, split ID/iso candidates, nonfiducial matches and cut boundaries.
Exercise missing/corrupt inputs, incompatible shards/configs, strict flag failures,
MBD failures and preservation of existing outputs. Full workflow checks cover
metadata and publication as well as physics objects.

Measure preparation time/bytes separately, first and warmed analysis time,
end-to-end time, peak RSS and scaling using the full action set. Include larger
data and typical/high-occupancy AuAu inputs; the previous 14/62-event data samples
cannot support a production performance claim. Performance is a safeguard and
scalability check; the main acceptance criterion is a clearly smaller, auditable
analysis implementation with unchanged physics definitions except the explicitly
documented RNG realization policy.

Historical planning status (2026-09-14): that turn planned the work only. No maker/config/input dataset had been changed,
no new numerical validation has run, and no conversion or Condor job has been
submitted. Three read-only reviews informed the input representation, complete
output contract and scaling/reproducibility choices. The local design checkpoint
is `2026-09-14-rdf-clean-design`; implementation was subsequently authorized; its execution uses new checkpoints
for the bounded phases above. The archived implementation contract superseded the proposed API names in this design;
the current direct-maker workflow has since superseded the RDF commands.
