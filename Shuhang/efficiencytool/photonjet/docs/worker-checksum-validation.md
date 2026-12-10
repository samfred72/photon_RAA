# Worker-side checksum validation

The chunk workflow now avoids reading original ROOT contents during planning,
status and merging. Full original MD5 checks run before and after each worker's
processing. Original-file size and nanosecond modification time provide subsequent
freshness checks; output checksums and exact coverage checks remain mandatory.

Implemented on `PPG12-2-simplify-histogram-maker` in `6022859`, with the validated
streaming-MD5 fix in `26b2715`. The maker, reader, physics, histogram booking and
configuration source files are byte-identical to baseline `5b29cae`. An existing
user formatting edit in the primary checkout was preserved outside these commits;
all numerical checks used clean detached `/tmp/ppg12-2-checksum-worktree`.

## Verification contract

| Stage | Original ROOT files | Other checks |
| --- | --- | --- |
| `chunks` | Regular file, canonical assignment, size and `mtime_ns`; no payload reads | Hash configuration, code, master/job lists and scientific dependencies |
| Worker | Check planned stats, hash contents, inspect UUID/schema/counts, process, rehash contents and recheck stats | Enforce assignment and scientific dependencies; publish complete output generation |
| Status / merge / check / yield | Check size and `mtime_ns`; no full source hashes or source ROOT opens | Hash outputs/dependencies; enforce generation, code/config/layout/RNG, plan binding and exact coverage |

Plans and provenance use format 4; completion markers use format 3. All identify
`worker-md5-stat-v1`. The backend, original schema and keyed RNG versions are
unchanged. Chunk metadata binds one job assignment; merged metadata binds every
job in the product plan. UUID duplication is rejected within workers and across
chunks at merge. Configured external MBD input is sealed at planning; enabled
external purity input is hashed for yield production.

A finalized, immutable input release is required. Plans seal metadata, while
workers record the content they actually process. A pre-start edit preserving
both size and timestamp is outside the planning guarantee; pre/post hashes also
do not establish a snapshot if a file changes and is restored during processing.
Regenerate plans and outputs after changing inputs. Earlier plan/output formats
must be regenerated rather than mixed with this contract.

## Results

Validation used ROOT 6.32.06, RooUnfold 3.1.0 and Python 3.13.0 on SDCC, with one CPU
per worker and frozen code/governance during each checkpoint.

- **39 fixtures passed in 106.334 seconds**, including populated pp yield/MC
  closure, a three-centrality × two-eta merge, exact assignments, old-format
  rejection, altered outputs/configuration/lists/corrections, changed original
  timestamps, and duplicate UUIDs discovered across separate jobs.
- Planning succeeded while original payload opens and ROOT/uproot imports were
  blocked. An invalid ROOT payload failed when its worker inspected it.
- `strace` observed status and data merge in a fresh process: **zero original-file
  opens**, with positive controls confirming configuration and chunk-output reads.
- The worker's final hash rejected a deliberate payload edit preserving both size
  and nanosecond timestamp.
- **14 numerical/title comparisons passed with zero differences**: six preserved
  fixture files plus eight pp/AuAu signal products. Four real-input runs processed
  three parts each, covering 84,000 unique events, through a planned job and a
  reversed direct list for each system. Results matched the accepted saved outputs
  exactly, including floating-point values and titles.
- **Four response audit comparisons matched exactly**: 471 pp and 1,193 AuAu
  candidate identities, each checked in both input orders. Worker-recorded source
  MD5, UUID and tree counts also matched the archived originals.

The first fixture attempt exposed a ROOT helper side effect:
`TMD5::FileChecksum` truncated modification timestamps to whole seconds. The fix
streams bytes through `TMD5::Update/Final`, preserving the MD5 algorithm and source
timestamps. The failed attempt and diagnosis remain archived.

Both successful checkpoints ended with zero changed dependencies. These are
bounded correctness and I/O checks, not a full-release throughput benchmark.
No production outputs were replaced and no Condor jobs were submitted.

## Evidence

The bookkeeping directory
[PPG12-2-worker-checksums-20260915](../.analysis-context/PPG12-2-worker-checksums-20260915/)
contains the checkpoint specifications, logs, compressed syscall trace, frozen
regression driver/manifest, numerical results, observations and failed-attempt
notes. The [earlier validation report](cpp-validation.md) retains the broader
412-part acceptance and Condor dry-run evidence for the unchanged physics code.
