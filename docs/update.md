# SQQ Update Notes

## Version 0.6.0

Release date: Dec 25, 2026 (Xmas Day).

- Added SQQ-Py pore and hydrate saturation reports. Run them inline with `analyze --pore-analysis` or replay saved Analyze geometry with `sqq psd --source`.
- Fixed slit binning, hydrate box fractions and PSD-only cage lists. Improved YAML errors, replay validation and per-frame memory use.

## Version 0.5.8

Release date: Nov 11, 2026 (single's day).

- **Track:** Raw trajectories can use parallel frame analysis (`-w`); cage identities are still linked in frame order. Imported-source Track remains serial.
- **Phase:** SQQ-Py adds `--phase-ratio`, requiring a shared-face neighbor match fraction strictly above `0.5` by default. Set `hydrate_cluster.assignment_rule: legacy` to retain the previous rule.
- **Cage information:** Track replaces `cage_observation.csv` with `gro/<frame>/cage_info_<frame>.csv`, including shared-face neighbor IDs and counts. Analyze can write the same format with `--output-type cage-info`. Track `all` no longer duplicates results under `track/all/`.
- **Release notices:** Interactive Analyze and Track check the latest GitHub release in the background, cache it for 24 hours, and never install updates. Disable with `SQQ_NO_UPDATE_CHECK=1`.
- **Documentation:** Updated the published citation and documented default VMD cage colors and engine report formats.

Development checks covered phase boundaries, serial/parallel Track equivalence, and matching per-frame cage CSVs across Py, native CPP, and imported-source Track.

## Version 0.5.7

### Short Summary

Version 0.5.7 is an efficiency release for the Track and render pipelines. Every optimization is output-neutral: the published GRO/XTC/membership/Tcl packages, `track_state.json` including its provenance digests, all CSV tables, and the precursor history are byte-identical to 0.5.6 output for the same input. Analyze and raw Track now spool their observation/event history to run-private disk, so workflow memory is governed by active/dormant matching state rather than trajectory-length history; render fragments are read once, and ordinary target sets read the source membership table once while unusually large sets use bounded batches. A persistent-ID target no longer re-analyzes its pre-birth prefix, and several small 0.5.6 follow-ups in terminal wording, frame accounting, and target reporting are closed. The release metadata is dated Sep 25, 2026 (Mid-Autumn Day).

### Main Changes

1. Bounded Track memory
   - Appends Analyze/raw-Track observations and events to a run-private SQLite spool, exposes deterministic repeatable ordered views for reports and targets, and deletes the store only after every consumer finishes. Active/dormant matching state remains in memory; the public `track_snapshots()` and `track_cages()` APIs retain their tuple-based behavior.
   - Writes `track_state.json` as a stream of frame, track, and event records in the unchanged `indent=2` layout, so neither the complete dictionary tree nor the complete JSON text is ever held in memory.
   - Streams the observation-level tables `cage_observation.csv` and `statistics/tracking_quality.csv` straight from the tracking data into their CSV files; only per-track and aggregate tables are still materialized and shared between consumers, and `track_info.md` derives its matching-quality summary from the observations directly.
   - Clears the full result and compact snapshot from each retained runtime outcome after ordered streaming consumers have processed it, avoiding a second trajectory-length snapshot sequence.
   - Declares the per-observation record classes (`FrameStamp`, `TrackCageSnapshot`, `TrackFrameSnapshot`, `CageObservation`, `CageTrack`, `TrackEvent`, and the engine's internal state records) with `__slots__`; public records use name-based pickle state that reads the dictionary representation written by 0.5.6 and the positional representation used by early 0.5.7 development builds.
   - Uses one deterministic engine-independent PBC-connected centroid reduction for ordinary SQQ-Py and SQQ-CPP cage output. This removes machine-epsilon accumulation-order differences from Track tie-breaks while retaining the native cage search, all full-precision coordinates, and every scientific cutoff.
   - The former in-memory path was measured on a synthetic 300-frame x 400-cage stream (117,620 observations): slotted records reduced accumulator retention from 298 MB to 138 MB and streaming reduced output-write overhead from 1.50 GB to 42 MB. Workflow spooling removes that remaining trajectory-length observation/event retention; direct in-memory-versus-spool validation produced equal state and 83 byte-identical Track files.
   - Real-data validation used a 1.417 GB, 1,001-frame LAMMPS trajectory. Analyze completed in 905.678 s with a 1.605 GB peak aggregate working set; source Track completed in 12.943 s with a 169.964 MB peak. Raw SQQ-Py Track over 63 selected frames completed in 663.684 s with a 244.113 MB peak and removed its private spool workspace after publication.

2. Single-pass render and provenance I/O
   - Parses each render fragment GRO exactly once while finalizing a package: the same lines feed fragment validation, the topology GRO, the membership TSV rows, and the XTC coordinates. Previously every fragment was read four times.
   - Computes the SHA-256 of the topology GRO, membership TSV (including the persistent-ID rewrite), and Tcl script while they are written, hashes the XTC once, and passes digests, atom count, and topology identity to provenance through `RenderBundle`. Analyze-side provenance therefore reads only the membership TSV once, for its structural self-check.
   - Hashes the source membership TSV and topology GRO while they are parsed in `--source` validation, so each is read once; the imported package is still verified in full because nothing about it is trusted.
   - Reads the frame count of a discovered package from the `frames=N` GRO title written since compact packages exist, scanning the membership TSV only for packages without it; validation still cross-checks TSV, XTC, and state frame counts.

3. Multi-target Track output without repeated work
   - Builds per-track target tables (`cage_track.csv`, `guest_residence.csv`, `statistics/guest_residence_lifetime.csv`, `statistics/occupancy_state_lifetime.csv`) by filtering the run-level rows on track ID and relabelling `target`; only frame-level and aggregate tables (population, events, lineage, transitions, survival, distribution, network) are rebuilt per target. Target files are unchanged.
   - Writes membership TSVs in batches of at most 128 targets (`rewrite_membership_for_targets`): ordinary requests retain one source-table pass, while larger requests use bounded additional passes instead of opening every destination and retaining every target map simultaneously. Duplicate normalized destinations are rejected; the single-target function remains a wrapper with identical validation and output.

4. Precursor history without a second analysis
   - Spools compact JSON precursor records (water-oxygen identities, residues, coordinates, render atom mapping, water-water edges, ring/half-cage/quasi-cage/cage water sets) into the run-private workspace only through the latest first appearance of the requested persistent IDs; later frames no longer perform unused record serialization or disk writes.
   - Reconstructs `precursor_state.csv`, `water_history.csv`, and precursor membership by reading and releasing one record at a time. The former re-analysis remains an automatic fallback when a record is missing and now classifies each completed fallback frame immediately, so neither path retains the complete prefix while both continue to write identical files. The `Precursor Pass` panel appears only in the fallback.

5. Shared residence segmentation
   - Introduces `segment_track` (maximal runs of directly consecutive frames sharing a key) and `segment_row` (duration, censoring, and gap fields of one segment) in `sqq.core.tracking`; guest residence and exact occupancy-state residence tables are written on top of them with unchanged rows. The same helpers are the basis for future type or phase residence tables.

6. Small 0.5.6 follow-ups
   - Names the worker backend on the parallel progress page: `N worker threads x M threads` for the thread backend, `N processes x M threads` for processes.
   - Stores one canonical `sampling.requested_frames` value in every run plan. GRO batches count all requested inputs, including read-only pre-scan failures; trajectories count the selected sampling grid rather than every available source frame. The final page uses that value, so `requested` cannot be smaller than `analyzed`.
   - Warns explicitly when a Track target matches no cage and its directory therefore contains empty tables and a render package without selections; a phase target on frames without hydrate phase labels additionally states that imported state cannot add them retroactively (`--source`) or that the automatically enabled raw-input cluster search produced no phase labels.
   - Stops `--source` Track from marking `hydrate_cluster.enabled: true` in its effective configuration for phase targets; imported state is read as saved, and only raw input runs the cluster search.

7. Release metadata and hygiene
   - Updates the Python package, configuration schema, native fallback, README, and design documentation to `0.5.7` (release metadata dated Sep 25, 2026; Mid-Autumn Day).
   - Removes the unused imports reported by static analysis in `io/input/gro_grouping.py`, `io/reporting/{csv_writer,frame_info}.py`, `ui/banner.py`, and `workflow/analyze/command.py`, and the unused `workflow/analyze/command.py::_has_tracking_state` helper. No behavior changes; every module still imports and the output matrix is unchanged.
   - Includes the run-private `io/tracking/precursor_record.py` and `core/tracking/spool.py` implementations in the source distribution; a clean-clone sdist build confirms both packaged paths.
   - Defines LF text and binary artifact handling in `.gitattributes`, and documents that space-saving hard-linked target GRO/XTC files are logically immutable SQQ outputs.

8. Maintenance validation
   - Adds focused regression contracts for progressive replacement of a cage's member waters, exact matching-threshold boundaries, irregular and equal physical frame times, equal-score ambiguous candidates, and split-lineage persistence while centers cross an orthorhombic periodic boundary.
   - Uses a fresh-root release matrix that is bound to an explicit candidate checkout, refuses to reuse old output directories, records and checks every expected exit status, keeps dependent Track cases on outputs from the same run, and separately checks configuration, warning, lock-cleanup, and render-package invariants omitted by byte comparison.
   - The post-fix working-tree matrix completed all 39 declared positive and negative cases. The complete local suite reported 153 passed and 18 explicitly retired/skipped tests, all 124 modules imported, pyflakes was clean, and the stricter 356-file/configuration equivalence subset had zero differences from the frozen post-optimization output. The final maintenance subset added 70 passing tests with 3 capability skips; a separately committed candidate snapshot passed 27 focused tests from a clean clone and built `sqq-0.5.7.tar.gz` successfully.
   - VMD 2.0.0a7 loaded both newly generated 1,001-frame Analyze and Track packages, executed the public SQQ commands, and retained a DynamicBonds radius modified at an intermediate frame while navigating to earlier and later frames. Repeated SQQ-Py and SQQ-CPP runs produced 38/38 exact non-timing files on a dense three-frame GRO and 36/36 on a 63-frame LAMMPS selection. A formal current-version Windows wheel remains a release packaging gate because the validation machine has no MSVC/NMake; this does not represent a scientific parity failure.

## Version 0.5.6

### Short Summary

Version 0.5.6 extends the existing water-shell-first `sqq track` analysis with matching-quality diagnostics, interval-aware duration reporting, conservative candidate/confirmed lineage events, directed cage-type transition statistics, guest/occupancy dynamics, and provenance-bound source validation. The deterministic candidate gates, scoring formula, Hungarian assignment, and default persistent `tID` results are preserved. It introduces no VMD command or rendering change. The release is dated Sep 7, 2026.

### Main Changes

1. Matching audit without identity changes
   - Records qualifying-candidate count, assigned/runner-up score and margin, acceptance-threshold margins, near-threshold state, and physical/frame gap evidence for every accepted continuation.
   - Classifies accepted matches as `secure`, `ambiguous`, or `gap_bridge` using `track.ambiguity_score_margin` and `track.near_threshold_tolerance`; both settings are diagnostic only.
   - Adds observation-level `statistics/tracking_quality.csv` and per-track minimum/mean evidence plus ambiguity/gap counts to `cage_track.csv`.

2. Duration and censoring definitions
   - Separates observed frames/span, sampled occupancy time, lifetime lower/upper bounds, frame/physical gaps, left/right censoring, and duration status. The compatibility `lifetime_ps` column remains available with its former sampled endpoint convention.
   - Treats an ordinary disappearance as interval-bounded between selected observations instead of an exact physical death time.
   - Adds optional `track.max_gap_ps`; its default `null` preserves frame-only gap behavior.
   - Treats guest and exact-occupancy residence boundaries adjacent to a recognition gap as unresolved lower bounds, with explicit left/right gap flags and no invented finite upper lifetime.
   - Keeps `lifetime_distribution.csv` descriptive and adds two discrete-time endpoint-convention tables to `statistics/lifetime_survival.csv`: `first_absence` uses the interval upper endpoint and `last_observed` the lower endpoint. Left-censored and time-unavailable samples are excluded and counted explicitly; right-censored samples remain in the risk set through their observed lower duration.

3. Temporal events and aggregate networks
   - Replaces newly generated undifferentiated split/merge events with `split_candidate`/`merge_candidate` evidence and one-additional-frame `split_confirmed`/`merge_confirmed` events. Archived state containing legacy `split`/`merge` remains readable.
   - Prevents ordinary persistent-neighbor overlap and shared-water-only branches from becoming confirmed lineage; confirmation rechecks destination water shells, topology, independent branch contributions, and optional PBC-aware distance.
   - Separates directly observed `type_change`/`phase_change` from `type_change_unresolved`/`phase_change_unresolved` across permitted cage-recognition gaps.
   - Adds `statistics/cage_lineage.csv` and directed `network/cage_transition_nodes.csv`/`cage_transition_edges.csv`; reciprocal directions remain independent and rates use directly observed source-state exposure.
   - Writes `network/cage_transition_network.png` only when transitions exist and an optional plotting backend is usable; the CSV representation is unconditional.

4. Guest and occupancy dynamics
   - Compares topology-stable guest IDs across directly consecutive observations and records entry, exit, exchange, exact identity-composition change, and empty/single/multiple occupancy changes.
   - Marks changes across an allowed cage gap as `unresolved_across_gap` rather than assigning a false event time.
   - Adds `statistics/guest_event.csv`, `guest_residence_lifetime.csv`, `occupancy_state_lifetime.csv`, and `occupancy_transition.csv`, including explicit gap-censored residence boundaries and using the existing non-exclusive polyhedron occupancy definition.

5. Compatibility and output ownership
   - Advances Track state to schema 4. Schema 2/3 recovers partial diagnostics only from archived thresholds and evidence; schema 1 preserves raw evidence but leaves threshold-dependent diagnosis unavailable because its effective thresholds were not archived. Archived cross-gap changes migrate to unresolved events.
   - Binds newly generated Analyze state to the complete render source through SHA-256 file identities plus topology, component, atom-count, frame/time, cage-identity, and Track-configuration fingerprints. Source Track validates the package before writing target output; legacy states remain structurally validated.
   - Writes the additive `statistics/` and `network/` directories at run level and inside every independently filtered Track target directory.
   - Leaves raw per-frame cage recognition, phase labels, guest occupancy assignment, rendering, and the primary Track identity algorithm unchanged.

6. Robustness and scalability
   - Solves disconnected candidate components independently without changing the global assignment contract; the 1x1 fast path retains the same candidate-versus-dummy decision as the dense solver.
   - Transfers compact Track snapshots from workers instead of complete frame results. Snapshot validation is separate from scientific frame status: Analyze preserves valid frame output and omits only the affected Track state, while raw Track fails.
   - Validates the complete effective raw-Track time sequence before analysis, including mixed stored and configured fallback times.
   - Preflights the SQQ-CPP native extension once before output creation, returns status 1 when every Analyze frame fails, and shows the first failure on the final page; partial non-strict success remains status 0.
   - Builds Track table inputs once, removes the unbounded parsed-track-ID cache, keeps `track_info.md` replacement crash-safe under the run-owned output lock, and inspects source XTC files without writing an offsets cache.

7. Code structure
   - Reorganizes the package by responsibility without changing behavior: `sqq.io.trajectory`, `sqq.io.lammps`, `sqq.io.pairs`, and `sqq.io.gro_grouping` move to `sqq.io.input.*`; `sqq.io.gro_writer` and `sqq.io.output_cleanup` move to `sqq.io.output.{gro_writer,cleanup}`; `sqq.core.{cage,graph,ring,ring_topology,components,half_quasi,phase,ice,spatial}` and `sqq.core.order` move to `sqq.core.sqq_py.*`; `sqq.core.{geometry,pbc,selection}` move to `sqq.core.common.*`; the `sqq.core.tracking` and `sqq.io.tracking` modules become packages (`engine`, `snapshot`, `targets`, `statistics`; `state`, `network`); `sqq.io.reporting.tables` becomes a package; `sqq.citation`, `sqq.display`, and `sqq.banner` move to `sqq.presentation.citation`, `sqq.presentation.graph_mode`, and `sqq.ui.banner`.
   - Only `sqq.api` (`load_config`, `read_frames`, `analyze_frame`) and `sqq.models` are stable import surfaces; the old module paths are removed rather than kept as aliases.

8. Release metadata
   - Updates the Python package, configuration schema, native fallback, help, README, and design documentation to `0.5.6`, released Sep 7, 2026.
   - Reprints the same selector-aware SQQ Banner above the completed terminal summary, including the dedicated `-e 00` and `-e 99` variants.

## Version 0.5.5

### Short Summary

Version 0.5.5 is a focused usability and release-maintenance update. It restores fast, synchronous VMD package loading, makes output-directory selection non-destructive, further condenses terminal output, and keeps the generated configuration self-documenting. The release is dated Aug 19, 2026 and is designated the Qixi Festival release.

### Main Changes

1. VMD loading and presentation
   - Loads the GRO topology, membership metadata, XTC trajectory, default view, and public commands in one deterministic synchronous initialization; `source` returns only when the renderer is ready or has failed explicitly.
   - Retains semantic VMD representations across frame changes so GUI-edited DynamicBonds radius, color, and material apply when moving to earlier or later frames.
   - Prints the shared SQQ Banner at source time, followed by the ready frame count, default view, and concise command guide.

2. Safe output-directory selection
   - Uses the requested output directory when it is absent or empty. If it already exists and is nonempty, SQQ selects the first available sibling suffix `_001`, `_002`, and so on instead of cleaning or overwriting it.
   - Shows the resolved output path in the run header and records the automatic rename in persistent metadata.
   - Removes the run-owned `.sqq.lock` after successful completion; failed or interrupted runs retain it as diagnostic evidence.

3. Compact terminal results
   - Omits the complete progress section for a one-task execution plan and keeps the multi-task progress table bounded.
   - Removes `Topology` and routine `Adjustments` from the terminal configuration, merges ring scope and timing fields, and prints the fixed unbolded citation sentence `Cages were identified and analyzed using SQQ.`
   - Prints validated absolute-path `source {...}` and `vmd -e "..."` commands in completed Analyze results when an SQQ render package was published.

4. Configuration and release maintenance
   - Adds explicit `# choices:` comments to the remaining generated YAML controls, keeping configuration options discoverable without expanding the CLI.
   - Updates the GitHub Actions used by the wheel/sdist release workflow to their Node.js 24-compatible major versions.
   - Updates the Python package, configuration schema, native fallback, help, and documentation version to `0.5.5`, released Aug 19, 2026 (`Qixi Festival`).

These changes affect output selection, renderer initialization, terminal presentation, generated configuration comments, and release automation. They do not change water-graph, ring, cage, occupancy, phase/domain, order-parameter, or Track-matching scientific definitions.

## Version 0.5.4

### Short Summary

Version 0.5.4 removes the generated VMD renderer's redundant all-frame startup pass, keeps Tcl help responsive while render data are loading, and replaces the verbose terminal dashboard with one compact page shared by running and completed analyses. Citation recommendations are now copy-ready manuscript sentences derived only from features and outputs that completed successfully. The release is dated Aug 19, 2026 and is designated the Qixi Festival release.

### Main Changes

1. Responsive VMD rendering
   - Sources only the current render frame and creates each semantic VMD representation lazily when that family/type/color layer is first needed.
   - Reuses stable SQQ representation identities and changes only their current-frame selections, so a user-edited DynamicBonds radius, color, or material remains effective on earlier and later frames; compatible layers first created after an edit inherit the matching family/type/radius-tier style.
   - Removes the redundant unbounded frame-by-representation cache and avoids complete-trajectory rescans from `show`, `color`, `pick`, and `clear`.
   - Keeps `sqq help`, `sqq -h`, and `sqq --help` available independently of render readiness; commands that require unfinished data return one concise loading message.
   - Uses one ownership-aware disposal path for repeated sourcing and failed initialization, cancelling callbacks, closing the membership handle, removing SQQ traces/graphics/representations, and deleting only the molecule owned by the script. Renderer state becomes `ready` only after the default view and traces initialize successfully.
   - Writes fixed component `P` metadata only for render frame 0 after validating an identical component signature in later frames; the Tcl reader remains compatible with older files containing redundant later-frame `P` rows.
   - Merges all generated Track target IDs before one default view update, eliminating repeated complete redraws for large target sets.

2. One-page terminal interface
   - Combines time metadata, input provenance, SQQ engine/version, graph resolution, ring scope, and optional HALF/QUASI/CLUSTER settings into compact fields.
   - Moves multi-file execution policy into `Analysis Progress`, removes repeated worker/completion counters, and displays at most five active files in one table.
   - Omits the execution row and one-item progress bar whenever the resolved plan contains exactly one task, including a directory containing one file, showing only its stage flow and timing.
   - Replaces the live area in place with compact results after publication; successful runs do not repeat status or output-directory fields already present above.
   - Keeps the normal successful completed page within a 35-line design target; no separate 80-column by 24-row final layout is introduced.
   - Requires automatic graph selection to resolve before the header and result metadata are shown, so the public display is only `auto -> hbond` or `auto -> oo`, never pending or omitted.

3. Feature-derived citation recommendation
   - Produces a copy-ready Methods/caption sentence from analyses that actually completed, including only applicable ring, half/quasi, cage, isomer, occupancy, phase/domain, order-parameter, rendering, or tracking work.
   - Builds one completed-feature evidence record per topology group before summary writing, merges actual group evidence for the root result, and makes the terminal and summary consume the stored record instead of inferring features independently.
   - Mentions VMD visualization only when the render package was successfully published and occupancy only when guests were actually available for evaluation.
   - Uses `Cage tracks were generated using SQQ.` for a one-frame Track result. Type transitions and lifetimes require at least two frames, while guest residence additionally requires actual guest membership in the selected observations.
   - Ends the recommendation with the provisional publication line and full GitHub URL.

4. Release metadata
   - Updates the package, configuration-schema, native fallback, help, and documentation version to `0.5.4`, released Aug 19, 2026 (`Qixi Festival`).

These changes affect renderer lifecycle, metadata volume, terminal presentation, and citation wording. They do not change water-graph, ring, cage, occupancy, phase/domain, order-parameter, or Track-matching scientific definitions.

## Version 0.5.3

### Short Summary

Version 0.5.3 aligns automatic graph resolution and scientific cage validation across SQQ-Py and SQQ-CPP, corrects hydrate spatial-core seeding and guest identity, and reduces native time and memory without relaxing any scientific cutoff or topology rule. It also makes output cleanup ownership-based, hardens configuration/API/runtime failure paths, and consolidates release metadata. The release is dated Aug 17, 2026.

### Main Changes

1. Python/C++ scientific parity
   - Uses one three-branch `auto` graph resolver before backend dispatch: all waters with at least two hydrogens select `hbond`, all waters with no hydrogen select `oo`, and mixed or incomplete hydrogen topology is rejected.
   - Makes native scientific validation unwrap each ring face through its own cyclic edges before face planarity, edge variation, and projected-area checks; whole-shell unwrapping remains responsible for cage volume and centroid.
   - Preserves the phase-specific anchors of each hydrate spatial core, but includes every validated core member and its internal shared-face evidence in the initial seed used for expansion.
   - Replaces `resname + resid` guest labels with one topology-stable `g########` identifier shared by Python occupancy, the native adapter, rendering, and Track guest residence.
   - Excludes zero-length bond vectors from the Q_l normalization divisor. For `nearest` or `lammps` fixed-neighbor modes, widespread cutoff shortfalls now produce one count-based warning without changing their established zero-value rule.

2. Exact native performance and memory
   - Uses deterministic cell-list candidate generation for periodic and non-periodic native graph construction instead of materializing all global water pairs.
   - Retains exact double-precision minimum-image distance and hydrogen-bond angle rechecks after candidate generation; no cutoff, candidate cap, topology requirement, or floating-point acceptance threshold is weakened.
   - Reuses frame-local ring adjacency and O-O/O-H vectors needed by repeated ring and F3/F4 operations, then releases those caches with the frame.
   - Clamps computed boundary-cell indexes in the shared Python candidate paths so a coordinate on a numerical upper boundary cannot address a cell outside the valid range.

3. Configuration and public API correctness
   - Makes an explicit `cluster-gro` or `cluster-detail` request a configuration error when cluster search is off. The broad `all` selector continues to mean all outputs applicable to the resolved engine/search scope.
   - Activates `output.center_resname` for synthetic center records and validates it as a 1-5 character non-whitespace ASCII GRO residue name.
   - Removes inactive `output.gro_atom_mode` and `output.context_role`/`context_roles` during legacy migration, emitting a warning and recording the adjustment instead of accepting dead settings silently.
   - Makes `ResolvedConfig` recursively read-only and provides an explicit isolated mutable-copy boundary for analysis.
   - Applies the same SQQ-CPP capability validator to API and CLI configuration. Textual false values such as `false`, `no`, and `off` no longer generate spurious unsupported-feature adjustments.

4. Output ownership and preflight safety
   - Writes `sqq_output_manifest.json` at the requested result root after a run and uses its validated relative paths for the next cleanup. Unchanged or unrelated user files are not claimed or removed.
   - Uses only conservative fixed-path cleanup for pre-manifest results; broad filename-pattern deletion is removed.
   - Completes configuration, input, topology/group, LAMMPS, and execution-plan checks before creating or cleaning the output directory.
   - Keeps publication atomic and validates that every ownership path remains inside the locked result root.

5. Runtime and command-line hardening
   - Treats closed or broken progress queues as a lost diagnostics channel rather than masking a worker failure; queue close/join paths are also guarded.
   - Closes partially opened and completed trajectory readers deterministically, stops task refill immediately after a fatal future, and records a task only after submission succeeds.
   - Serializes process-global numerical thread-limit changes across concurrent API calls and applies optional limits to already loaded numerical libraries.
   - Decodes platform CPU-probe output defensively. Expected configuration, input, I/O, lock, and analysis failures now end with one `Error: ...` line and status 2; `SQQ_DEBUG=1` restores a traceback for development.

6. Stable VMD representations across frames
   - Keeps each SQQ display and pick-highlight layer in one stable VMD representation while the trajectory frame changes; frame callbacks update only its atom selection with `mol modselect` and use `none` for an empty layer.
   - Preserves DynamicBonds radius, color, and material changes made in VMD's Graphics Representations window when moving to both earlier and later frames. Explicit SQQ view/style changes, reset, or re-sourcing can still rebuild or reset SQQ-owned layers, and user-created representations remain untouched.

7. Release and module metadata
   - Uses `sqq/_version.py` as the authoritative source for Python package metadata, scikit-build-core, CMake, the compiled extension, CLI output, and release-wheel consistency checks.
   - Synchronizes version `0.5.3` and release date `Aug 17, 2026` across the package.
   - Restores valid Python module-docstring placement before future imports so runtime introspection receives the intended module documentation.
   - Centralizes deterministic connected-component traversal and adds shared Ruff and mypy development configuration.

### Compatibility and Result Impact

- Ordinary valid-input graph, ring, cage, occupancy, F3/F4, and output definitions are unchanged; native acceleration still applies exact scientific checks.
- Enabling scientific cage validation can change SQQ-CPP acceptance for a PBC-crossing face that was previously unwrapped through an unrelated cage-wide image. This is a parity correction with SQQ-Py.
- Hydrate phase/domain assignment can change when a validated spatial-core member was previously omitted because it was not itself an anchor. Anchors still remain mandatory phase evidence.
- Q_l can change only for a water whose selected vector list contains a zero-length vector; the divisor now counts the vectors that actually enter the spherical-harmonic sum.
- Guest identifiers intentionally change to topology-stable values. Aggregate occupancy and residence quantities are unchanged when the former labels were unique; former residue-label collisions are corrected.
- Reused result directories gain `sqq_output_manifest.json`. Explicit cluster outputs with cluster search off now fail instead of disappearing silently, and expected CLI errors no longer print a traceback unless debug mode is enabled.
- VMD frame navigation now retains each active SQQ representation and changes only its current selection, so GUI-edited DynamicBonds styles apply on both sides of the frame where they were changed.

## Version 0.5.2

### Short Summary

Version 0.5.2 reorganizes SQQ into explicit configuration, model, scientific-core, workflow, runtime, reporting, rendering, and UI layers. Analyze and Track now share one typed execution plan and runner; Track state is independent of optional VMD output; reporting and render publication have single owners; and the supported Python API is explicit. Confirmed compatibility, worker-shutdown, configuration, pair-identity, and packaging problems are fixed. Python, configuration schema, CMake, and native-core metadata are synchronized at `0.5.2`, dated Aug 13, 2026.

### Main Changes

1. Explicit package architecture
   - Splits configuration, public models, scientific algorithms, command workflows, execution runtime, reporting, rendering, and terminal UI into responsibility-specific packages.
   - Keeps SQQ-Py and SQQ-CPP as peer frame-analysis backends with one normalized `Frame`/`FrameResult` contract.
   - Removes the former monolithic compatibility modules instead of retaining duplicate implementations.
   - Moves F3/F4, Steinhardt Q, MCG, and DHOP into `core/order`; renames the half/quasi and hydrate-phase modules to match their responsibilities.

2. Unified Analyze and Track execution
   - Uses one `RunPlan`, frame-task contract, execution policy, and `AnalysisRunner` for single files, grouped GRO inputs, stacked GRO, XTC/TRR, and LAMMPS.
   - Uses ordered serial/thread/process execution, non-blocking progress events, bounded in-flight work, and deterministic cleanup after a fatal worker error.
   - Streams raw Track results into the temporal accumulator without retaining every `FrameResult` in long trajectories.
   - Builds persistent Track state and its six normalized CSV tables independently of `sqq-render`; enabling or disabling VMD output no longer changes tracking availability.

3. Reporting and rendering ownership
   - Separates logical report tables, CSV/XLSX writers, frame info, transactions, and dashboard construction under `io/reporting`.
   - Publishes Analyze and Track visualization data only through the render service as an atomic four-file GRO/XTC/membership-TSV/Tcl package.
   - Moves Track target render discovery, membership conversion, naming, Tcl composition, and publication under `io/render`, while `io/tracking` owns only state and tabular data.
   - Embeds the shared Tcl template in `io/render/tcl_template.py`; generated VMD scripts and command grammar remain unchanged.

4. Configuration and public API
   - Splits defaults, migration, presets, capability normalization, overrides, validation, resolution, and serialization into explicit configuration modules.
   - Records the requested selector, effective engine/profile, graph-mode reason, and every compatibility adjustment in the resolved YAML.
   - Generates the complete order-parameter choices comment from the same source used by validation and help output.
   - Adds supported `sqq.load_config`, `sqq.read_frames`, and `sqq.analyze_frame` Python entry points plus typed configuration, input, and analysis exceptions.

5. Confirmed bug and compatibility fixes
   - Removes a Track f-string construct that prevented Python 3.10/3.11 CLI import and extends wheel startup checks to import the CLI and execute version/help commands.
   - Rejects mixed or incomplete water-hydrogen topology in automatic graph mode instead of silently reporting a pending or ambiguous effective mode.
   - Resolves pair-file identifiers once to oxygen atom indices and passes the same explicit edge set to both engines; the native core no longer guesses whether an integer is an atom index or water ordinal.
   - Makes accelerated spatial pair output unique and deterministic, matching the fallback contract.
   - Replaces Python ring-search integer bitmasks with bounded path membership while preserving canonical ring results.
   - Removes inactive fast-closure settings and records legacy keys only as ignored migration adjustments.

6. Version and native packaging
   - Synchronizes `pyproject.toml`, Python package metadata, configuration schema, CMake project, native-core version, and wheel validation at `0.5.2`.
   - Keeps native source in source distributions, installs only the compiled extension in platform wheels, and excludes local validation data from published packages.

### Compatibility and Result Impact

- Valid graph, ring, half/quasi-cage, closed-cage, phase/domain, occupancy, order-parameter, and temporal-matching definitions are unchanged.
- Scientific regression tables remain unchanged for valid inputs. Inputs with ambiguous automatic graph topology or ambiguous pair identifiers now fail explicitly instead of selecting an unintended interpretation.
- Report values, four-file render-package layout, VMD commands, and generated Tcl behavior remain compatible.
- Existing YAML is migrated. Removed fast-closure keys are ignored and recorded; SQQ-CPP still normalizes unsupported half/quasi options rather than failing solely because an older general-purpose YAML enabled them.

## Version 0.5.1

### Short Summary

Version 0.5.1 adds stable topology-position water identity, persistent cross-frame cage IDs, and raw/source `sqq track` workflows with explicit gaps, independent target directories, normalized Track tables, and target-specific render packages. Render packages now preserve complete input frames by default and expose optional component context in VMD. Raw persistent-ID tracking adds a bounded second precursor pass, while the terminal now ends on final results and feature-aware citation guidance. Python, configuration schema, CMake, and native-core metadata are synchronized at `0.5.1`, dated Aug 9, 2026.

### Main Changes

1. Persistent Analyze cage identity
   - Reduces each completed frame to stable atom-identity, cage-topology, center, phase, and guest snapshots while the normal Analyze result is still in memory.
   - Links cages deterministically across selected frames and writes `track/track_state.json` plus observation, track/lifetime, event, population, guest-residence, and lifetime-distribution CSV files.
   - Rewrites cage-center and cage-membership records in the compact Analyze TSV from frame-local cage numbers to persistent IDs when the complete selected-frame sequence is available.
   - Refuses to bridge missing Analyze fragments silently; a discontinuous or partial render sequence keeps its valid scientific output but skips persistent-ID publication with a diagnostic.

2. `sqq track` workflow
   - Adds `track` to root help alongside `init`, `analyze`, and `vmd`.
   - Accepts raw trajectory/stacked-GRO input through the shared readers and engines, including `-dt`, or imports an existing Analyze result through `--source`. With neither input form, it discovers one state under the current directory.
   - Inherits the Analyze engine from source `sqq_config_resolved.yaml`, preserves its `sqq-py` or `sqq-cpp` identity in terminal and newly resolved metadata, and applies C++ half/quasi normalization for an SQQ-CPP source.
   - Normalizes raw Track to one serial worker and uses a fixed configuration/state/CSV/target-render output set independent of `--output-type`.
   - Supports `--target all`, cage types, hydrate phases, persistent IDs, and comma-separated mixed targets. Every target is filtered and written independently as `all/`, `type_<type>/`, `phase_<phase>/`, or `cage_<tID>/`; a phase target automatically resolves `find_cluster` to `on` and requires SQQ-Py.
   - Keeps the complete lifecycle for any track that matches a type or phase at least once. A persistent-ID raw-input target with pre-birth frames uses a second pass over only the required prefix to write precursor-state/member-water history and add precursor VMD membership; imported state reports precursor history as unavailable rather than fabricating it.

3. Scientific matching and events
   - Uses stable water atom identity and member-water overlap/Jaccard as primary evidence, with cage topology and orthorhombic-PBC center displacement as secondary constraints. Guest continuity is only a deterministic tie-break.
   - Applies global one-to-one assignment and stable ID ordering. It records birth, death, type change, phase change, split, merge, and explicit gap events.
   - Makes `track.gap_frame` an explicit selected-frame tolerance. The default `0` ends a track at the first missing observation; a positive value records every bridged gap in observations and events.
   - Reports left/right censoring and keeps guest residence non-exclusive when a guest belongs to several cages.

4. Shared Track visualization
   - Writes a self-contained four-file `sqq_track.*` package for every target and reuses the same Tcl renderer/manifest contract as Analyze.
   - Keeps Analyze and Track VMD command grammar aligned. `sqq target save` writes the currently selected persistent cage ID or IDs to `sqq_target.txt` beside the render files.
   - Makes YAML `render.atom_scope: full` the default for Analyze and raw Track under both SQQ-Py and SQQ-CPP. GRO/XTC render frames preserve all input atoms, including water hydrogens, complete guests, additives, environment/walls, and other retained components; `compact` preserves the legacy water-oxygen plus complete-guest topology.
   - Adds `P` component records to the membership TSV and `sqq show component all|water|guest|additive|environment|other|RESNAME` plus matching `sqq color component ...` controls. The default sourced view remains cage-only (`sqq show cage all`) and context stays hidden until requested.
   - Splits large component memberships into bounded `P` rows, preventing full-system TSV fields from exceeding CSV-reader limits without changing atom membership.
   - Preserves additive show/color behavior, center/guest picking, white background, persistent cage selection, and sparse membership metadata. Source Track inherits the topology and atom scope of its imported Analyze bundle.

5. Final terminal results and citation recommendation
   - After all selected outputs finish, interactive runs clear the completed progress panel and redraw `Basic Information`, `Configuration`, `Analysis Results` or `Tracking Results`, and `Citation Recommendation`.
   - Reports requested/analyzed/successful/failed frames, total/analysis/write time, mean time per successful frame, status, and result path. Redirected output is never cleared.
   - Builds the recommendation only from analyses and outputs that actually completed, then appends the provisional publication line and full GitHub URL.

6. Package organization
   - Adds parallel public backend contracts under `core/sqq_py` and `core/sqq_cpp`; native C++17 source now lives below `core/sqq_cpp/native`.
   - Places command entry points under `workflow`, runtime worker entry points under `runtime`, terminal result rendering under `ui`, configuration/model compatibility packages under `config` and `models`, and reporting/rendering under `io`.
   - Extracts the shared VMD Tcl implementation into the packaged `io/render/sqq_cage.tcl` resource while preserving generated script content and wheel/sdist inclusion.
   - Retains established import paths through compatibility exports for the 0.5.x transition.

7. Validation
   - Covers stable IDs, water-membership change, orthorhombic PBC translation, type/phase changes, birth/death, split/merge, guest residence, deterministic assignment, `-dt`, explicit gap handling, state/table round trips, source/raw CLI workflows, mixed targets, final terminal snapshots, and automated Analyze/Track render-package checks.
   - A 10,000-frame streaming regression completed with bounded memory rather than retaining every frame result.
   - The existing scientific, output-layout, transaction, sampling, VMD, engine-contract, and terminal regressions remain green.

### Compatibility and Result Impact

- Ring, half/quasi-cage, closed-cage, phase/domain, occupancy, and order-parameter definitions are unchanged. Tracking adds a temporal identity layer over accepted per-frame cages.
- Aggregate per-frame scientific counts remain unchanged. Cage IDs in a complete Analyze render bundle intentionally change from arbitrary frame-local labels to persistent `tID` values.
- Full-frame versus compact rendering changes visualization atoms and file size only; graph, ring, cage, phase, occupancy, order-parameter, and tracking results are unchanged.
- Old Analyze render packages remain readable by `sqq vmd`, but `sqq track --source` requires the 0.5.1 `track/track_state.json` output.
- Existing YAML remains readable. The new `track` section has defaults and does not change ordinary Analyze matching thresholds outside persistent-ID construction.

## Version 0.4.3

### Short Summary

Version 0.4.3 adds the `sqq vmd` terminal command and an embedded render-package manifest. The command locates Analyze render scripts, validates the files actually declared by each Tcl script, and prints absolute-path commands for the VMD Tcl Console and terminal. The visualization package remains four files; scientific analysis and render data are unchanged.

### Main Changes

1. VMD command-line helper
   - Adds `vmd` to root `sqq -h` and provides `sqq vmd [PATH]` plus `sqq vmd -h`.
   - Accepts the current directory, a result/render directory, or one SQQ `.vmd.tcl` file.
   - Lists multiple recognized scripts in stable absolute-path order without launching VMD.
   - Prints adjacent `source {...}` and `vmd -e "..."` commands for every package.

2. Embedded render manifest
   - Embeds a non-executable, machine-readable JSON manifest inside each newly generated Analyze Tcl script.
   - Records the actual topology GRO, coordinate XTC, and membership TSV names, roles, and required status.
   - Keeps the existing four-file `sqq_render/` layout; no separate manifest file is added.
   - Uses a general file list and package kind so future Track render packages can reuse the format without fixed filenames.

3. Validation and compatibility
   - Checks required paths for existence, regular-file type, nonzero size, unsafe paths, and unresolved SQQ placeholders without reading the full XTC or executing Tcl.
   - Falls back to static parsing of declared SQQ paths in older Tcl scripts that do not contain a manifest.
   - Returns status `0` for complete packages, `1` for recognized but incomplete packages, and `2` for an invalid path or no recognized SQQ script.
   - Generates terminal `sqq vmd -h` and VMD `sqq -h` command text from one shared definition.

### Compatibility and Result Impact

- Existing `sqq analyze` commands, YAML files, graph/ring/cage definitions, phase assignments, order parameters, and result values are unchanged.
- GRO, XTC, and membership TSV contents are unchanged. Only the generated Tcl gains comment-only manifest metadata.
- Existing Tcl render packages remain supported through safe legacy path parsing.


## Version 0.4.2

### Short Summary

Version 0.4.2 corrects the expanded product name to **Shell Quant Qualifier** across the command-line help and documentation, refreshes the terminal banner, and synchronizes the Python package, configuration schema, native core, CMake project, and wheel validation metadata at `0.4.2`, dated Aug 1, 2026. Scientific analysis definitions and result values are unchanged.

### Main Changes

1. Product identity
   - Corrects the root-help product sentence to `Shell Quant Qualifier`.
   - Keeps the banner title, Python package description, README, and design documentation consistent with the canonical full name.
   - Refreshes the four-line terminal banner without changing analysis behavior.

2. Release metadata
   - Synchronizes `pyproject.toml`, Python package metadata, YAML schema, CMake project, native-core version, and wheel validation at `0.4.2`.
   - Retains the release date Aug 1, 2026.

### Compatibility and Result Impact

- Command syntax, configuration semantics, graph/ring/cage algorithms, order parameters, phase assignment, and generated scientific data are unchanged.
- The visible differences are limited to corrected product text, banner presentation, and version metadata.

## Version 0.4.1

### Short Summary

Version 0.4.1 replaces the memory-amplifying cage-state representation in both SQQ-Py and SQQ-CPP with one independently implemented exact sparse GROW contract. Ring-edge incidence is stored once in compact sparse form; each active search branch owns only local edge counts and its open frontier. All eligible branches remain searchable, state limits default to unlimited, and a positive diagnostic guard fails the frame instead of publishing partial cages. This removes the E8 memory failure without relaxing topology, geometry, precision, or cage definitions. The release also includes the multi-frame output and per-water F3/F4 work developed after 0.3.11. Package, configuration schema, native core, and CMake metadata are synchronized at `0.4.1`, dated Aug 1, 2026.

### Main Changes

1. Exact sparse cage search
   - Replaces frame-wide Python integer masks and C++ dynamic bit vectors for every ring, edge, and state with compact ring-to-edge and edge-to-ring incidence.
   - Stores only the selected ring IDs, local edge-use counts, and open edges for an active branch; push/undo updates reuse branch storage.
   - Chooses a constrained open edge deterministically and traverses every eligible neighboring ring. Candidate count is never used as a scientific pruning rule.
   - Releases exact duplicate-state history after each seed finishes instead of retaining it for the full frame.
   - Builds ring centers, normals, and adjacency only for enabled analyses that need geometry or ring-to-ring relationships.

2. Exactness and failure contract
   - Changes `cage.max_state_per_seed` and `cage.max_total_state` defaults to `0`, meaning unlimited.
   - Treats positive values as diagnostic safety guards. Exceeding either value raises a frame error and publishes no partial cage set.
   - Retains `cage.max_boundary_candidate` only for configuration compatibility; it no longer truncates a candidate list.
   - Disables the legacy fast-closure recovery path. Older YAML that requests it is normalized to `false` and records an adjustment.
   - Keeps all closed-polyhedron, manifold, Euler, trivalent-vertex, optional scientific-geometry, occupancy, and isomer checks unchanged.

3. Python/C++ parity and deterministic IDs
   - Uses the same sparse state semantics, deterministic branch order, exact visited-state key, and hard-limit behavior in both engines.
   - Applies a final canonical order based on cage type, water membership, and face topology so equal Py/CPP cage sets receive equal frame-local cage IDs.
   - Keeps IDs frame-local; persistent cross-frame cage tracking remains assigned to SQQ 0.5.1 and is not included here.

4. Output reliability work consolidated into 0.4.1
   - Routes reports for XTC/TRR/LAMMPS/DCD, stacked GRO, multiple trajectory paths, and multiple GRO/XYZ inputs directly to `info/<frame>_info.md`.
   - Routes selected per-frame structures to `gro/<frame>/`, while a single ordinary one-frame GRO/XYZ retains the compact frame-root layout.
   - Cleans known stale SQQ artifacts when reusing an output root while preserving unknown user files.
   - Stages and transactionally publishes per-frame and summary outputs so failures do not expose a mixed or partial new result set.
   - Adds opt-in `f3-gro` and `f4-gro` outputs containing complete water molecules; each oxygen carries its defined per-water value.
   - Resolves automatic graph mode before the terminal header and initial runtime metadata are written. Public output now uses only `auto -> hbond` or `auto -> oo`; heterogeneous GRO groups report one exact value per result group.
   - Prints one final-output status line after the 100% analysis panel and before render, Excel/CSV, and resolved-config publication, so long summary writes no longer appear stalled.

5. Scale, parity, and regression validation
   - E1-E4 full scientific cage identities match the archived 0.3.11 Python baseline and the new Python/C++ engines. E3 canonical frame-local IDs also match between the two new engines.
   - E5-E6 full scientific cage identities match between the new Python and C++ engines. E7-E8 use the exact C++ path; Python was intentionally not run at those sizes because it would add long validation time without changing the shared contract.
   - E6: 126,224 waters and 21,952 cages; Py/CPP full cage hashes match. Measured analysis time was about 220.6 s for Py and 20.4 s for CPP, with peak process memory about 1.57 GiB and 0.88 GiB respectively.
   - E7 CPP: 298,792 waters and 52,728 cages completed in about 54.9 s with about 1.98 GiB peak process memory.
   - E8 CPP: 1,088,000 waters, 1,280,000 rings, and 192,000 cages completed in about 196.4 s core analysis time. The strict full-identity validation harness completed in about 223.7 s with about 5.26 GiB peak process memory, replacing the former 120-348 GB growth and termination.
   - Positive guard tests fail for both engines without leaving a successful JSON result. The maintained external regression suite passes 51 tests.

   | Fixture | Structure | Waters | Rings | Cages | SQQ-Py analysis | SQQ-CPP analysis | Measured peak RSS | Identity check |
   | --- | --- | ---: | ---: | ---: | ---: | ---: | --- | --- |
   | E1 | sH | 544 | 640 | 96 | 2.08 s | 0.26 s | not sampled | 0.3.11 = Py = CPP |
   | E2 | sI | 2,944 | 3,456 | 512 | 5.08 s | 0.61 s | not sampled | 0.3.11 = Py = CPP |
   | E3 | sII | 8,704 | 10,240 | 1,536 | 9.36 s | 1.57 s | not sampled | 0.3.11 = Py = CPP |
   | E4 | sII | 29,376 | 34,560 | 5,184 | 34.72 s | 5.09 s | not sampled | 0.3.11 = Py = CPP |
   | E5 | sH | 68,000 | 80,000 | 12,000 | 244.32 s | 30.21 s | Py 0.63 GiB; CPP 0.51 GiB | Py = CPP |
   | E6 | sI | 126,224 | 148,176 | 21,952 | 220.64 s | 20.40 s | Py 1.57 GiB; CPP 0.88 GiB | Py = CPP |
   | E7 | sII | 298,792 | 351,520 | 52,728 | not run | 54.87 s | CPP 1.98 GiB | expected exact counts |
   | E8 | sII | 1,088,000 | 1,280,000 | 192,000 | not run | 196.43 s | CPP 5.26 GiB | expected exact counts |

6. Release and provenance
   - Synchronizes `pyproject.toml`, Python package metadata, YAML schema, CMake project, and native-core version at `0.4.1` with release date Aug 1, 2026.
   - Documents the sparse search as an independent SQQ implementation of standard graph-incidence and backtracking techniques.

### Compatibility and Result Impact

- The cage topology and accepted scientific object set are unchanged for validated overlapping fixtures. Sparse storage changes representation and traversal cost, not coordinates, numerical precision, graph edges, ring definitions, or cage acceptance rules.
- Canonical final ordering can change an arbitrary 0.3.11 frame-local cage number while preserving the cage type, water set, face set, isomer, guests, and every aggregate value. SQQ-Py and SQQ-CPP now agree on those frame-local IDs.
- A user-configured positive state limit no longer returns a warning plus partial cages; it is now an explicit hard failure. Use `0` for the default unlimited exact search.
- Legacy `fast_closure: true` remains readable but is disabled with a recorded adjustment. It no longer supplements or changes GROW output.
- The consolidated output-layout changes affect generated-file placement and lifecycle only. Scripts consuming multi-frame Markdown reports should read `info/<frame>_info.md`.

## Version 0.3.11

### Short Summary

Version 0.3.11 fixes the remaining VMD cage-center/guest picking problems and simplifies output selection. `sqq-render` now owns one indivisible underscore-named render package, main and detail CSV files share `summary/`, and SQQ-Py/SQQ-CPP use explicit engine-specific summary schemas. The new combinable `default` selector extends an engine preset without repeating it. Package, configuration schema, and native-core metadata are synchronized at `0.3.11`, dated Jul 31, 2026. Scientific analysis definitions are unchanged.

### Main Changes

1. Cage-center selection
   - `sqq pick center` automatically enters VMD Atom Label mode; users no longer need to select Query manually.
   - Reads the internal pickpoint tag returned by VMD graphics metadata instead of assuming that it equals the graphics object ID.
   - Clicking a yellow center highlights the exact cage; water-atom clicks remain ignored.
   - Removes temporary atom labels created by VMD without enabling persistent SQQ labels.

2. Guest selection and stable highlighting
   - `sqq pick guest` automatically enters VMD Pick mode and handles `vmd_pick_atom` callbacks.
   - Clicking any atom of a mapped guest highlights its complete molecule and every cage containing it.
   - Uses persistent yellow DynamicBonds and orange CPK highlight layers whose atom selections are updated in place.
   - Guests without cage membership continue to report that state without inventing a cage assignment.

3. Release synchronization and validation
   - Synchronizes Python package, configuration schema, CMake project, native core, and wheel validation at `0.3.11` with release date Jul 31, 2026.
   - Adds regression coverage for automatic mouse modes, graphics-tag mapping, atom-label cleanup, persistent highlight layers, repeated picks, and repeated Tcl sourcing.

4. Unified output selection
   - Makes `--output-type` public and adds combinable `default`, for example `--output-type default,summary-detail-csv`.
   - Keeps `all` and `none` exclusive and records the expanded, deduplicated effective list.
   - Removes the public `sqq-cage-gro` and legacy `vmd` types; both now report that `sqq-render` should be used.
   - Sets SQQ-Py defaults to `info,sqq-render,summary-xlsx` and SQQ-CPP defaults to `info,sqq-render,summary-csv,summary-detail-csv`.

5. Render package and filenames
   - Treats `sqq-render` as one indivisible package under `sqq_render/`.
   - Renames package members to `sqq_cage.gro`, `sqq_cage.xtc`, `sqq_cage.membership.tsv`, and `sqq_cage.vmd.tcl`.
   - Removes stale legacy hyphen-named files when a result directory is reused.

6. Unified main/detail summaries
   - Makes `summary-xlsx` and `summary-csv` use one main-table builder.
   - Keeps SQQ-Py main tables for connection/ring/half/quasi/cage/optional cluster/order/ice; keeps the applicable SQQ-CPP subset for cage and F3/F4.
   - Moves cage occupancy and cage isomers to `summary-detail-csv`; SQQ-Py additionally writes exact quasi-cage isomers.
   - Writes main, detail, and optional cluster-detail CSVs into the same configured `summary/` directory with disjoint filenames.
   - Retires `output.summary_detail_dir`; old files in the default `summary_detail/` directory are removed conservatively by known filename only.


### Compatibility and Result Impact

- Graph, ring, half/quasi, cage, occupancy, hydrate phase/domain/boundary, order-parameter, and ice algorithms are unchanged.
- The compact GRO/XTC/membership data model is unchanged; use the 0.3.11 Tcl script for the corrected interactive behavior.
- Existing `show`, `color`, `pick`, and `clear` commands are unchanged. Output types `sqq-cage-gro` and `vmd` are removed; use `sqq-render`.
- Cross-frame cage tracking and persistent cage IDs remain deferred.

## Version 0.3.10

### Short Summary

Version 0.3.10 fixes LAMMPS native-time propagation, makes Analyze terminal output deterministic, and replaces the unreliable VMD atom-based cage picker with explicit cage-center and guest pick paths. The compact renderer now stores PBC-aware cage centers and complete guest groups in its sparse TSV metadata. Center picking uses graphics pick points, guest picking uses VMD atom-pick events, labels remain independently controlled, and internal redraws stay quiet. Package and native-core metadata are synchronized at `0.3.10`, dated Jul 30, 2026. Scientific topology and classification definitions are unchanged.

### Main Changes

1. LAMMPS native frame timing
   - Passes `input.lammps.timestep × units-to-ps` to the MDAnalysis LAMMPS dump reader.
   - Removes the reader's fallback `dt = 1 ps` warning without globally suppressing warnings.
   - Keeps `real`, `metal`, and `nano` trajectory times consistent with SQQ's existing physical-time sampling logic in serial and process-worker readers.

2. Deterministic terminal output
   - Prints the SQQ banner before input/configuration preflight and emits it exactly once.
   - Keeps Basic Information and Configuration as one complete header before progress starts, including multiple-GRO topology-group fields.
   - Uses one in-place progress panel only on an interactive terminal; redirected/captured output uses at most 21 plain 5% checkpoints and never writes normal progress through stderr.
   - Coalesces nonfatal warnings, when present, into one deduplicated Diagnostics section after progress; an empty run adds no diagnostics block.
   - Makes progress finalization idempotent, removes the unused `tqdm` runtime dependency, and keeps fatal-error output separate from ordinary status output.

3. Reliable VMD cage-center picking
   - Writes each frame-local cage's existing PBC-aware center to `sqq-cage.membership.tsv` in explicit angstrom coordinates.
   - `sqq pick center` draws a yellow center sphere plus a VMD graphics pick point and listens to `vmd_pick_graphics`, selecting the exact clicked cage.
   - Water-atom clicks are intentionally ignored in center mode because one water may belong to several cages.
   - Frame changes clear only the transient selection, rebuild current-frame pick points, and retain the chosen pick mode.

4. Reliable VMD guest picking and label state
   - Writes complete guest-molecule atom groups to the sparse membership TSV.
   - `sqq pick guest` listens to `vmd_pick_event`; clicking any guest atom highlights the complete guest and every cage containing it.
   - Zero, one, and multiple cage memberships are handled explicitly; overlapping memberships are not reduced to an arbitrary first cage.

   - `sqq pick center` shows center markers without text by default. Text is controlled only by `sqq show label [on|off]`; the historical `lable` spelling remains a compatibility alias.
   - Internal frame redraws are silent. Only explicit `show`, `color`, `pick`, `clear`, and actual graph-mode changes print VMD status lines.

5. Release synchronization and validation
   - Synchronizes Python package, configuration schema, CMake project, native core, and wheel-test metadata at `0.3.10` with release date Jul 30, 2026.
   - Adds external regression coverage for LAMMPS physical `dt`, warning visibility, terminal stream/order behavior, TSV center/guest records, center/guest callbacks, multi-membership handling, frame changes, and repeated Tcl sourcing.


### Compatibility and Result Impact

- Graph, ring, half/quasi, cage, occupancy, hydrate phase/domain/boundary, order-parameter, and ice algorithms are unchanged.
- `sqq-cage.membership.tsv` gains explicit cage-center and guest-group records/columns; keep it together with the matching 0.3.10 Tcl script.
- Existing `sqq show`, `sqq color`, and output-type names are unchanged.
- Terminal formatting and stream ownership change, but resolved configuration, scientific tables, and structure membership do not.
- Cross-frame cage tracking and persistent cage IDs remain deferred; Analyze identifiers are still frame-local.

## Version 0.3.9

### Short Summary

Version 0.3.9 introduces a compact public CLI, `-e` / `--engine`, singular `--pair`, separate input/resolved configuration files, canonical singular YAML, engine-aware half/quasi `auto` settings, scientific component roles, and graceful SQQ-CPP normalization. Visualization output is replaced by a compact four-file `sqq_render/` package: one topology GRO, one coordinate XTC, one sparse per-frame membership/time TSV, and one VMD Tcl loader. Run-isolated staging, an output-root process lock, bounded cleanup retries, and nonfatal post-finalization cleanup warnings prevent a completed Analyze run from failing with `Directory not empty`. Package and native-core metadata are synchronized at `0.3.9`, dated Jul 30, 2026. Cross-frame cage tracking is deferred and is not included in this release.

### Main Changes

1. Compact VMD visualization package
   - Writes `sqq_render/sqq-cage.gro` as the stable atom topology and first selected render frame only.
   - Writes `sqq_render/sqq-cage.xtc` with the coordinates and orthorhombic box for every selected render frame.
   - Writes `sqq_render/sqq-cage.membership.tsv` as sparse per-frame metadata, preserving render/source frame indexes, physical time, graph mode, cage/guest membership, cage type, and optional frame-local phase/domain/cluster identifiers.
   - Writes `sqq_render/sqq-cage.vmd.tcl`, which loads the neighboring GRO, XTC, and TSV; users keep all four files together and source only the Tcl script.
   - Keeps `sqq-cage-gro` as the one-frame topology-only selector. `sqq-render` implies it and writes the complete four-file package.
   - Replaces the previous repeated full-text GRO trajectory and Tcl frame-splitting path, reducing output size and VMD load overhead without changing per-frame scientific results.

2. Visualization atom and component roles
   - The compact renderer contains every selected water oxygen plus every atom of each selected guest.
   - Water hydrogens, additive, environment, and other components are excluded from the default visualization package; scientific water/guest selections remain explicit.
   - Added water, guest, additive, environment, and other component roles.
   - Automatic LAMMPS mapping still recognizes strict water and methane topologies, while unrelated bonded components such as walls are retained deterministically as environment/other context instead of causing a mapping failure or entering the water graph.
   - Explicit type and role maps remain authoritative.

3. Compact public CLI
   - Replaced public `-m` / `--mode` with `-e` / `--engine`; accepted values remain `00`, `py`, `99`, and `cpp`, with `py` as the default.
   - Old `--mode VALUE` and `-m VALUE` invocations exit with status 2 and print the exact `--engine` / `-e` migration form rather than running through an alias.
   - Renamed explicit pair input from `--pairs` to singular `--pair`; old `--pairs FILE` exits with status 2 and prints `Use: --pair FILE`.
   - Analyze exposes only `-i/-t/-c/-o/-e/-w/-dt/-b/-s`, `--find-half`, `--find-quasi`, `--find-cluster`, `--order-parameter`, `--pair`, and help.
   - Advanced input, LAMMPS, ring/quasi/cage/cluster, Q_l, pair-ID, backend, and output controls moved to YAML.
   - Removed legacy compatibility spellings `--workers`, `--no-q`, `-q`, `--q-degree`, `--mcg3`, `--dhop30`, and `--topology`.

4. Configuration files and canonical YAML
   - `sqq init` writes `sqq_config.yaml` by default; `-o` selects a different template destination, and either form refuses to overwrite an existing file.
   - Analyze never rewrites the user file. Every result root instead owns `sqq_config_resolved.yaml`, containing the final effective engine, graph, worker, output, input/LAMMPS, adjustment, status/failure, and timing state.
   - A run without `-c` uses built-in defaults rather than auto-loading a current-directory YAML file.
   - The generated template includes `#` section/choices comments, defaults `ring.size` to `[4, 5, 6]`, and treats duplicate mapping keys and unknown public keys as errors.
   - The canonical selector is top-level `engine`, collections are singular, physical units appear in key names, order selection is `order_parameter.enabled`, and pair settings are `graph.pair_file` / `graph.pair_id`.
   - Legacy top-level `mode`, `graph.bond_mode`, and `order.parameter` migrate with warnings to `engine`, `graph.mode`, and `order_parameter.enabled`. Plural 0.3.x collection keys remain readable; generated and resolved files use the canonical schema.
   - Generic `sqq init` output uses `half_cage.enabled: auto` and `quasi_cage.enabled: auto`; auto resolves on for SQQ-Py and off for SQQ-CPP.
   - Legacy YAML that explicitly enables Python-only half/quasi work under C++ is disabled with one concise warning; inactive quasi layer controls and incompatible half/quasi output types are normalized and recorded instead of aborting cage analysis.

5. Engine display and release synchronization
   - Terminal, info, and summary metadata use `SQQ engine: sqq-py` or `SQQ engine: sqq-cpp`; compound labels such as `py (sqq-py)` are removed.
   - README documents the primary `py` and `cpp` behavior; compatibility details for `00` and `99` remain in design and release documentation.
   - Updated Python package metadata, native core metadata, CMake, help/version output, README, design notes, and release notes to `0.3.9`.
   - Release date metadata is Jul 30, 2026.

6. Analyze output-finalization reliability
   - Gives every Analyze invocation and topology group a private fragment workspace instead of sharing one fixed `.sqq-cage-fragments` directory.
   - Holds an output-root process lock for the complete run. A second process targeting the same root stops before cleanup or output writes and reports the owning PID/host when available.
   - Retries transient `ENOTEMPTY`, `EBUSY`, `EACCES`, and `EPERM` cleanup failures with bounded backoff, covering Linux and delayed shared-filesystem removal.
   - Treats a persistent temporary-workspace cleanup failure as a warning after successful finalization; completed files remain valid and the retained temporary path is reported.
   - Propagates the private workspace through serial, threaded, process, trajectory, multi-GRO, SQQ-Py, and SQQ-CPP execution paths.
   - Adds focused tests for run isolation, cross-process output locking, transient and persistent cleanup failures, repeated output-root use, multi-process multi-GRO output, and 1,001-frame compact finalization.

7. Visualization naming and Tcl interaction
   - Uses `sqq-cage.vmd.tcl`, matching the `sqq-cage.gro`, `sqq-cage.xtc`, and `sqq-cage.membership.tsv` stem.
   - Keeps the public output-type selector `sqq-render` unchanged and removes stale root-level or legacy-named visualization files when a reused output root is finalized successfully.
   - Keeps cage, guest, phase, cluster, and domain display/color commands, labels, current-frame center/guest picking, additive show layers, deterministic cage-family ordering, and the white VMD background.
   - Cage, cluster, and domain identifiers remain frame-local in 0.3.9; this release does not assign persistent cross-frame cage IDs.


### Compatibility and Result Impact

- Per-frame graph, ring, half/quasi, cage, occupancy, phase, order-parameter, and ice definitions are unchanged.
- The visualization atom inventory intentionally changes to water oxygens plus complete guests; ordinary scientific GRO outputs retain their established schemas.
- The visualization trajectory representation changes from repeated full-text GRO blocks to one topology GRO plus XTC coordinates and sparse TSV metadata. Keep all four files in `sqq_render/` and source `sqq-cage.vmd.tcl`.
- Scripts must replace `-m/--mode` with `-e/--engine` and `--pairs` with `--pair`; advanced CLI overrides must move to canonical YAML.
- User configuration and resolved runtime configuration are separate files. Newly written configuration uses singular canonical names.
- Output locking, fragment staging, cleanup, and failure-semantics changes do not alter scientific results.
- Cross-frame cage tracking, persistent IDs, lifetime/event/residence tables, and Track-specific render packages are intentionally excluded from 0.3.9 and are planned for a later release.

## Version 0.3.8

### Short Summary

Version 0.3.8 replaces raw frame-count stride sampling with exact physical-time sampling, adds streamed stacked-GRO trajectory input, and separates standard half-cage search from layered quasi-cage search. XTC, TRR, supported LAMMPS trajectories, and stacked GRO use one `-dt` / `--delta-time` contract. Search and output metadata now state which open-patch analyses were enabled. Package and native-core metadata are synchronized at `0.3.8`, released Jul 25, 2026.

### Main Changes

1. Physical-time frame sampling
   - Removed `--trajectory-stride` and `input.trajectory_stride` without a compatibility alias.
   - Added `-dt` / `--delta-time PS` and `input.delta_time_ps`; omission analyzes every stored frame.
   - Reads native times from XTC/TRR metadata, LAMMPS step/timestep/unit conversion, or stacked-GRO title `t=` / `time_ps=` values.
   - Requires a positive requested interval that is at least and an integer multiple of a regular native interval. Missing, decreasing, or irregular time metadata fails explicitly instead of selecting approximate frames.
   - Preserves original frame times and records the native interval, requested interval, raw frame step, and selected/total frame counts in terminal, `config.yaml`, info, and main summary.

2. Stacked GRO trajectories
   - A single `.gro` input may contain repeated complete title/count/atom/box blocks and is streamed rather than loaded as one large text object.
   - Every frame must retain the same atom count and ordered residue/atom identity; topology changes fail before scientific analysis.
   - Coordinates, optional velocities, boxes, and semicolon annotations are validated per frame. A GRO supplied as `--top` remains single-frame only.
   - One stacked GRO follows the trajectory path and may use `-dt`; multiple independent GRO files retain topology grouping and do not accept one shared delta-time schedule.

3. Independent half/quasi search controls
   - Added `--find-half on|off`, `--find-quasi on|off`, `half_cage.enabled`, and `quasi_cage.enabled` for SQQ-Py.
   - `--quasi-max-layer` / `quasi_cage.max_layers` applies only while quasi search is enabled; contradictory requests fail before analysis.
   - Standard half-cages and nonstandard layered quasi-cages can now be calculated independently. When both are off, the search and progress stage are skipped.
   - Explicit disabled-category GRO output requests fail instead of producing misleading empty structure files. SQQ-CPP continues to reject both Python-only searches.

4. Validation and documentation
   - Added external regression coverage for exact time selection, nonmultiple rejection, stacked-GRO comments/velocities, topology mismatch, CLI removal, and half/quasi linkage.
   - Verified XTC selection, LAMMPS time discovery, a complete stacked-GRO analysis, direct half/quasi combinations, Python compilation, and the established 0.3.x regression suite.
   - Updated README, design documentation, release metadata, and development notes.

### Compatibility

- Commands and YAML using trajectory stride must change to a physical interval, for example `--trajectory-stride 10` on a 10 ps trajectory becomes `-dt 100`.
- With `-dt` omitted and both open-patch searches enabled, existing single-frame and trajectory scientific results are unchanged.
- Disabling half or quasi search intentionally removes only that result family and its related report content; closed-cage, phase, order-parameter, and ice definitions are unchanged.
## Version 0.3.7

### Short Summary

Version 0.3.7 stabilizes frame-local sI/sII/sH phase assignment without temporal smoothing. Exact local fingerprints remain high-confidence evidence, while a conservative spatial-consensus path can initialize a coherent domain when no single cage has a perfect first shell. Phase-specific anchors, compatible graph 2-cores, and the existing two-contact expansion prevent one marginal contact from switching an entire domain on or off. Public phase and boundary categories remain unchanged, and a frame produces the same assignment alone or in a compatible batch. Package and native-core metadata are synchronized at `0.3.7`, released Jul 25, 2026.

### Main Changes

1. Distributed spatial phase evidence
   - Added coverage, purity, and harmonic-support scoring for partial sI/sII/sH first-shell fingerprints.
   - Requires coverage >= 0.50, purity >= 0.50, support >= 0.55, and component mean support >= 0.60.
   - Prunes the phase-compatible candidate graph to its degree-2 core and requires at least three cages plus the phase-defining large-cage hexagonal connection.
   - Uses `5^12 6^2`, `5^12 6^4`, and `4^3 5^6 6^3`/`5^12 6^8` as phase-specific spatial anchors; shared `5^12` cages do not become mandatory competing anchors.

2. Deterministic per-frame domains
   - Retains strict fingerprints and the supplemental sH composite as high-confidence evidence.
   - Expands strict and spatial evidence through the established mutually compatible face labels and two-contact rule.
   - Uses only the current frame. No previous/next frame, persistent cage id, hysteresis, interpolation, or moving average affects classification.
   - Keeps sI, sII, sH, boundary, ambiguous, unclassified, and isolated ownership rules mutually exclusive as before.

3. Regression and trajectory validation
   - Synthetic tests cover a coherent sI spatial core with no strict seed and sparse/mixed negative fingerprints.
   - On the supplied 815--845 ns diagnostic window, zero-sI frames decreased from 15 to 0, on/off transitions from 10 to 0, maximum adjacent change from 53 to 18 cages, and total variation from 542 to 205.
   - The specified 410 ns `51262_00003` and 1000 ns `51262_00053` counterexamples remain boundary cages rather than sI cages.
   - Current 0.3.x tests and boundary regressions pass; archived tests tied to removed 0.2.x interfaces remain historical fixtures.

4. Metadata and acknowledgements
   - Synchronized Python, C++ core, CMake, and wheel-publish checks at `0.3.7` with release date Jul 25, 2026.
   - Added Zhenchao Li and Yifei Hu to the surname-alphabetized README acknowledgements and retained only the approved ordering sentence.

### Compatibility

- No CLI option, output type, table, or public phase name is added or removed.
- Phase counts can intentionally differ from 0.3.6 when a coherent spatial domain previously disappeared because its last strict local seed was missing.
- Cluster search remains SQQ-Py-only and opt-in except in mode `00`; SQQ-CPP scientific outputs are unchanged apart from version metadata.

## Version 0.3.6

### Short Summary

Version 0.3.6 makes the generated VMD renderer additive across commands and across object families. A single `sqq show` can combine cage, guest, phase, cluster, and domain groups; the first show replaces the startup cage-all view, later shows add deduplicated selections, and `sqq clear` restores the default view and colors. Cross-family rendering is deterministic with guests last. The source welcome and full Tcl help now describe the same interface. Scientific analysis, annotations, counts, and report values are unchanged. Package and native-core metadata are synchronized at `0.3.6`, released Jul 23, 2026.

### Main Changes

1. Compound additive `show`
   - Extended the grammar to `sqq show <family> <target...> [<family> <target...>]...`.
   - Added cross-family commands such as `sqq show cage 512 guest 512` while retaining every valid single-family form.
   - The first `show` after source/reset replaces the initial `cage all` view; later `show` commands add to the current view.
   - Canonical family/target selections are deduplicated, including repeats within one command and across commands.

2. Reset and deterministic rendering
   - `sqq clear` removes custom selections and color overrides, restores the initial cage-all view, and rearms first-show replacement.
   - Cross-family layers always render as `phase -> cluster -> domain -> cage -> guest`, independent of command order.
   - The cross-family order is separate from the existing fixed cage-topology priority.
   - `sqq color <family> <target...> <color>` remains a one-family command.

3. Source welcome and full help
   - Replaced the verbose source output with a compact `SQQ VMD Renderer` welcome showing the default view, additive mode, command forms, and two examples.
   - `sqq help`, `sqq -h`, and `sqq --help` remain equivalent and now print the complete usage, family descriptions, layer lifecycle, reset behavior, and examples.

4. Version metadata
   - Synchronized Python package, native C++ core, CMake, and publish checks at `0.3.6`.
   - Retained the release date Jul 23, 2026.

### Compatibility

- Existing single-family commands such as `sqq show cage 512 51264` remain valid.
- `sqq color` does not accept compound family groups; issue separate color commands for separate families.
- Regenerate `sqq-render.vmd.tcl` to use compound `show`, additive state, `sqq clear`, deterministic family order, and the revised help.
- These changes affect VMD interaction and representation order only; cage detection, scientific classification, annotations, and report values are unchanged.

## Version 0.3.5

### Short Summary

Version 0.3.5 replaces mode `50` with the explicit single-worker `py` default, makes all four presets GRO-clean by default, adds family-qualified VMD cage/guest controls, and moves authoritative runtime metadata from `run_config.yaml` to `config.yaml`. Detailed configuration sheets are removed from XLSX/CSV summaries while the compact dashboard Configuration block remains. The release also adds project acknowledgements in surname-alphabetical order without implying contribution rank. Scientific topology and order-parameter algorithms are unchanged. Package and native-core metadata are synchronized at `0.3.5`, released Jul 23, 2026.

### Main Changes

1. Mode names and exact defaults
   - Removed mode `50` and introduced `py` without a compatibility alias; `py` is the command default.
   - Retained modes `00`, `py`, `99`, and `cpp`.
   - Modes `py` and `cpp` default to one worker; modes `00` and `99` retain the 100% automatic-core policy with one physical core reserved. Explicit `-w` remains authoritative.
   - Modes `00` and `py` default to `info,sqq-cage-gro,sqq-render,summary-xlsx`.
   - Modes `99` and `cpp` default to `info,sqq-cage-gro,sqq-render,summary-csv`.
   - No mode emits ordinary, classified, or cluster GRO files by default. The corresponding `--output-type` values remain available explicitly.
   - Mode `00` still enables cluster search; that search populates selected info/main-summary output without implicitly selecting `cluster-gro`.

2. Explicit VMD cage and guest commands
   - The generated script starts with `sqq show cage all` and prints concise help when sourced.
   - Added `sqq -h` and `sqq --help` as equivalents of `sqq help`.
   - Replaced inferred object syntax with `sqq show <family> <target...>` and `sqq color <family> <target...> <color>` for `cage`, `guest`, `phase`, `cluster`, and `domain`.
   - Cage and guest targets accept `all`, cage types, exact cage IDs, and multiple targets where applicable.
   - Cage networks use DynamicBonds; guests use CPK. Cage/guest colors are independent, and guests assigned to multiple cages use the fixed cage-type priority.
   - `sqq-cage.gro` retains guest-to-cage memberships and every atom of a multi-atom guest.
   - `SQQ graph: <mode>` is printed when the script loads and thereafter only when the effective graph mode changes.

3. Runtime `config.yaml` and compact summaries
   - Replaced mandatory output-root `run_config.yaml` with `config.yaml`.
   - The file records final SQQ version, mode/engine, input metadata, requested/effective graph modes, requested/resolved workers, normalized output types, status/failures, and summary-write metadata.
   - Runtime configuration is written atomically for running, successful, and failed states.
   - Removed the detailed `config` worksheet from `summary.xlsx` and `config.csv` from `summary/`.
   - Retained a compact Configuration block on the summary dashboard.

4. Documentation and acknowledgements
   - Updated README and design documentation for the four modes, exact output presets, Tcl cage/guest commands, and runtime configuration ownership.
   - Replaced drive-specific Tcl examples with `source {path/to/sqq-render.vmd.tcl}`.
   - Added the approved README Acknowledgements section. Contributors are listed alphabetically by family name; ordering does not indicate relative contribution.

### Compatibility

- `-m 50` is rejected; use `-m py` or omit `-m`.
- Scripts generated before 0.3.5 retain their embedded commands. Regenerate the Tcl/GRO pair to use family-qualified cage/guest controls and guest memberships.
- Bare commands such as `sqq show 512` and `sqq color 512 blue` are not aliases; use `sqq show cage 512` and `sqq color cage 512 blue`.
- Consumers of `run_config.yaml`, the XLSX `config` worksheet, or `summary/config.csv` must use output-root `config.yaml` instead.
- Ordinary and cluster GRO output remains available only through explicit `--output-type` selection.
- Mode renaming, output routing, Tcl controls, and report consolidation do not change per-frame graph, ring, cage, occupancy, cluster, or order-parameter values.

## Version 0.3.4

### Short Summary

Version 0.3.4 adds deterministic topology grouping for multiple GRO inputs, separates incompatible systems into independent result roots, changes the default main-summary CSV directory to `summary/`, and adds an information-only safety fallback above 26 topology groups. The grouped scheduler still uses one worker pool, resolves `auto` graph mode once per group, and validates a shared GRO topology against every input. It also makes `sqq show all` the generated VMD renderer's default all-cage command and gives overlapping cage types a deterministic display priority. Per-frame scientific algorithms and values are unchanged; the multi-GRO aggregation and output paths are intentionally different. Package and native-core metadata are synchronized at `0.3.4`, released Jul 23, 2026.

### Main Changes

1. Version metadata
   - Updated Python package, native C++ core, CMake project, and wheel-publish checks to `0.3.4`.
   - Updated root help and `sqq -v` / `sqq --version` to report `Release date: Jul 23, 2026`.

2. Multiple-GRO topology grouping
   - Added a pre-scan for invocations containing two or more GRO files.
   - The fingerprint contains atom count and ordered contiguous residue blocks, with each block represented by `resname` and ordered `atomname` values.
   - Titles/times, coordinates, velocities, boxes, and numeric atom/residue IDs do not affect the fingerprint; atom or residue-block order and identity do.
   - Groups are assigned in first-occurrence order. One topology uses the requested root; 2-26 topologies use independent `result_A` through `result_Z` roots.

3. Group-aware output layout
   - Each normal group owns its own run config, selected summary, `info/`, optional `gro/`, and selected annotated cage GRO/VMD renderer.
   - The requested root keeps the batch `run_config.yaml` source-to-group manifest when multiple groups exist.
   - `summary-csv` now defaults to `summary/`, with one UTF-8-SIG CSV per logical summary table. `summary.xlsx` and `summary/` may coexist when both main-summary types are selected.
   - More than 26 groups activate a whole-run information-only fallback. All readable GRO files are analyzed, but only the root run config and `info/*_info.md` are retained; no partial lettered groups, summaries, detail files, GRO, or renderer are produced.

4. Group scheduling, graph resolution, and topology validation
   - All GRO topology groups share one worker pool and bounded submission queue instead of running one group at a time.
   - Tasks carry both a global progress index and group-local frame index, preserving source order while keeping each group summary and annotated bundle internally ordered.
   - Requested `auto` graph mode is preserved in configuration but resolves once to `hbond` or `oo` for each topology group; SQQ-Py and SQQ-CPP consume the same resolved group setting.
   - A shared GRO `--top` is checked against every GRO input before analysis. A mismatch fails with the exact incompatible source rather than silently applying one topology to heterogeneous inputs.

5. VMD all-cage command
   - Replaced `sqq show cage` with `sqq show all` and made it the generated script's startup view; the removed spelling has no `show` alias.
   - Kept `sqq show phase`, `sqq show cluster`, and `sqq show domain` as whole-category selectors.
   - Added `all` as the cage-category color target, for example `sqq color all default`.

6. Deterministic shared-edge rendering
   - Separated cage topology priority from color choice and command argument order.
   - Nonstandard cages form the lowest layers, followed by `512 < 51262 < 51263 < 51264 < 435663 < 51268`; explicitly selected or recolored cage IDs form the final highlight layers.
   - A single layer retains the 0.125 angstrom radius. Multi-layer views distribute topology tiers over 0.125-0.130 angstrom so higher-priority coincident edges remain visible without unbounded line growth.
   - Generic cage IDs recover their canonical cage type when applying type-level color overrides.

7. Validation
   - Validated topology-fingerprint semantics, stable first-occurrence grouping, the exact 26-group A-Z boundary, the 27-group information-only fallback, and non-strict malformed-input scanning.
   - Retained focused Tcl tests for `show all`, rejection of `show cage`, reversed argument order, fixed standard-cage priority, bounded radii, exact-ID highlights, and generic-cage aliases.
   - Verified clean reuse transitions between multi-group, single-group, and information-only layouts; analysis or summary-write failures finalize root and group manifests as `failed`.

### Compatibility

- Single GRO files and trajectory inputs retain their established analysis/output paths.
- Multiple GRO files that previously shared one aggregate output are now combined only when their topology fingerprints match; incompatible systems receive separate result roots.
- The default `summary-csv` directory changes from `summary_csv/` to `summary/`; the public output-type name remains `summary-csv`.
- More than 26 topologies intentionally suppress every optional output except per-frame info, even when a mode or explicit request selected other files.
- Regenerate `sqq-render.vmd.tcl` to use `sqq show all` and deterministic cage layering.
- Grouping and routing do not change graph, ring, cage, cluster, occupancy, or order-parameter values for an individual frame.

## Version 0.3.3

### Short Summary

Version 0.3.3 adds `-t` as the short topology option, makes `input.lammps.type_map` optional for unambiguous standard water/methane DATA topologies, and replaces the generated VMD renderer's category commands with compact object-based `show` and `color` commands. Explicit LAMMPS mappings remain authoritative, and both SQQ-Py and SQQ-CPP consume the same resolved mapping. Package and native-core version metadata are synchronized at `0.3.3`, released Jul 22, 2026.

### Main Changes

1. Automatic LAMMPS atom-type mapping
   - When `input.lammps.type_map` is absent or empty, SQQ derives H/O/C candidates from DATA masses and type comments, then validates molecule graphs from DATA Bonds.
   - Automatic water recognition requires exactly one O plus two H atoms and two O-H bonds; automatic all-atom methane recognition requires exactly one C plus four H atoms and four C-H bonds. A clearly carbon-labeled unbonded singleton is accepted as a united-atom methane guest.
   - Valid DATA molecule IDs are retained. Invalid shared IDs are rebuilt deterministically only when all Bonds components have unique supported identities; the fallback is reported explicitly.
   - One numeric atom type must have one consistent inferred role. Ambiguous masses, conflicting roles, unsupported molecule compositions, or insufficient topology evidence fail before analysis and request an explicit map.
   - A non-empty user `type_map` always takes priority and retains the existing strict complete-map validation.
   - The inferred map and provenance are written to `run_config.yaml`, per-frame info, and main-summary configuration. The inference runs in the shared Python LAMMPS adapter, so SQQ-Py and SQQ-CPP receive identical normalized atoms and frames.
   - The default `guest.center_atoms` now maps `MET` to atom name `C`. Automatically inferred single-site and all-atom LAMMPS methane therefore use the carbon atom as the guest center; multi-atom methane no longer falls back to a whole-residue centroid for cage occupancy.

2. Topology CLI alias
   - Added `-t` as the short form of `--top` / `--topology`.
   - Unambiguous standard LAMMPS input can now run directly as `sqq analyze -i traj.lammpstrj -t system.data -m 99` without `-c`.

3. Version metadata
   - Updated the Python package and native-core version to `0.3.3`.
   - Updated root help and `sqq -v` / `sqq --version` to report `Release date: Jul 22, 2026`.
   - Updated CMake and wheel-publish native-version checks to require `0.3.3`.

4. VMD object commands
   - Replaced the former `sqq cage`, `sqq phase`, `sqq cluster`, and `sqq domain` commands in newly generated render scripts with `sqq show <object...>`; `sqq show <category>` shows an entire category.
   - Added automatic object recognition for registered cage labels, delimiter-free generic-cage aliases such as `4151062`, full frame-local cage IDs, phase labels, cluster IDs, and domain IDs. Multiple explicit selections are accepted within one family.
   - Added `sqq color <object> <color>`, accepting a VMD color name, ColorID, or `default`. Overrides do not depend on the current selection and remain active across show and frame changes in the current VMD session.
   - Reconstructed `51262_00053`, `cluster_00001`, and `domain_00001` names from compact GRO annotations. Such numeric IDs remain frame-local rather than tracked physical identities.
   - Cage objects are grouped by effective ColorID during rendering, so a single-cage override remains visible in an all-cage or cage-type view without creating one representation per cage.
   - Set the rendered DynamicBonds cylinder radius to 0.125 angstrom, corresponding to a 0.250 angstrom edge diameter.
   - Removed the duplicate cage-type atom-membership lists from Tcl state and deduplicated phase/cluster/domain atom lists per frame, reducing renderer memory without changing selected atoms.
   - Added a trajectory-wide object registry so misspelled cage, cage-ID, cluster-ID, and domain-ID targets fail instead of silently selecting nothing.
   - Coalesced rapid frame callbacks, preserved user-created VMD representations by tracking only SQQ-owned stable representation names, and reset pending/color state when a script is sourced again.
   - Ordered color layers by override specificity so exact cage highlights are drawn after default, category, and cage-type layers.
   - Kept the annotation format and scientific cage/cluster results unchanged.
   - Focused Tcl tests cover object parsing, category and multi-object selection, mixed-family rejection, ID reconstruction, named/numeric/default colors, and override precedence.

### Compatibility

- Existing explicit LAMMPS type maps and the long `--top` / `--topology` options retain their behavior.
- Automatic inference changes input setup only; a successfully inferred map represents the same atoms as the equivalent explicit map and does not alter cage algorithms, mode presets, or output defaults.
- Non-water/methane, ambiguous, or incomplete DATA topologies still require an explicit YAML mapping.
- Newly generated `sqq-render.vmd.tcl` files use the new object command interface. Automation written for the 0.3.2 category commands must use `sqq show cage`, `sqq show phase`, `sqq show cluster`, or `sqq show domain` instead.
- The Tcl command change affects visualization control only; GRO annotations, cage detection, classification, counts, and other scientific outputs are unchanged.

## Version 0.3.2

### Short Summary

Version 0.3.2 reorganizes the four analysis presets, adds strict orthorhombic LAMMPS trajectory input, adds a run-level annotated cage trajectory with a reusable VMD renderer, and strengthens cage acceptance in both engines. Modes `00` and `50` use SQQ-Py; modes `99` and `cpp` use SQQ-CPP. Mode `09` is removed. Requested `auto` graph selection is now reported together with the graph actually used.

The default command remains mode `50`. Mode-specific outputs are now explicit, and mode `cpp` does not generate classified `cage-gro` unless the user selects it. Package and native-core versions are `0.3.2`, released Jul 20, 2026.

### Main Changes

1. Modes and output presets
   - Mode `00`: SQQ-Py, `hbond`, 4/5/6 rings, 100% worker policy, cluster search on, and `info,gro,sqq-cage-gro,sqq-render,summary-xlsx,cluster-gro`.
   - Mode `50`: SQQ-Py, `auto`, 4/5/6 rings, 50% worker policy, cluster search off, and `info,sqq-cage-gro,sqq-render,summary-xlsx`.
   - Mode `99`: SQQ-CPP, `hbond`, internal 4/5/6 rings, 100% worker policy, no cluster support, and `info,gro,sqq-cage-gro,sqq-render,summary-csv`.
   - Mode `cpp`: SQQ-CPP, `auto`, internal 4/5/6 rings, 50% worker policy, no cluster support, and `info,sqq-cage-gro,sqq-render,summary-csv`.
   - Automatic percentages continue to reserve one physical core. Explicit `-w` / `--worker` overrides the preset.
   - `sqq-render` implies `sqq-cage-gro`. Enabling cluster search in mode `50` populates selected info/main-summary outputs but does not implicitly add split `cluster-gro`.

2. Orthorhombic LAMMPS input
   - Added LAMMPS DATA plus `.dump` / `.lammpstrj` and LAMMPS `.dcd` input through one Python adapter shared by SQQ-Py and SQQ-CPP.
   - Added `input.trajectory_stride` / `--trajectory-stride`; legacy `input.xtc_stride` is migrated during configuration loading.
   - Added physical `real`, `metal`, and `nano` unit conversion to the internal nm/ps representation, explicit atom-style handling, and a required YAML atom-type map.
   - DATA molecule IDs become SQQ residue IDs, DATA atom IDs become atom IDs, and every frame is reordered into stable DATA atom-ID order.
   - Fully periodic orthorhombic boxes are supported, including changing NPT lengths. Tilted/triclinic boxes, mixed or nonperiodic dump boundaries, `units lj`, missing molecule IDs, incomplete type maps, and topology/trajectory ID mismatches fail before analysis.
   - Selected LAMMPS frames use the existing process scheduler; each worker owns and closes a private MDAnalysis Universe.

3. Annotated cage trajectory and VMD renderer
   - Added output types `sqq-cage-gro` and `sqq-render`; the visible files are `sqq-cage.gro` and `sqq-render.vmd.tcl` in the run root.
   - `sqq-cage.gro` concatenates complete GRO blocks in successful frame order. It preserves source atom order, coordinates, box, and optional GRO velocities without PBC movement.
   - Compact ASCII annotations begin at column 69 after the optional velocity fields and encode all cage memberships plus optional phase, domain, and cluster assignments. Nonmembers use `m=-`.
   - The VMD script temporarily splits the run-level GRO for loading, removes its temporary files, and renders cage topology by default. Its public command is `sqq cage|phase|cluster|domain|help`.
   - Split per-frame structure GRO remains controlled by `gro` / individual structure output types. `cluster-gro` remains a separate cluster-search-dependent output.

4. Reporting and robustness
   - Terminal completion, `*_info.md`, summary configuration, run metadata, and annotated GRO titles report resolved graph selection as `auto -> hbond`, `auto -> oo`, or a counted mixed result across frames.
   - Terminal, per-frame info, and summary configuration now include normalized input format, trajectory stride, topology, and applicable LAMMPS provenance.
   - GRO input now preserves optional velocity fields and ignores SQQ semicolon annotations after the fixed-width record.
   - LAMMPS selection and per-frame molecule inventories use explicit DATA molecule IDs, so interleaved atom rows no longer split one molecule into several reported molecules.
   - `auto` now chooses hydrogen bonds only when every selected water has usable hydrogen coordinates; otherwise both engines choose O-O connectivity.
   - Fixed the mixed-graph display return path and restored worker-local XTC/TRR Universe initialization after adding the LAMMPS dispatch.
   - Interrupted or failed bundle generation removes temporary fragments and partial visible files.

5. Mandatory cage topology validation
   - SQQ-Py and SQQ-CPP now always require every candidate shell to use each edge exactly twice, satisfy `V - E + F = 2`, form one edge-connected face shell, have one cyclic face link around every vertex, and contain only trivalent shell vertices.
   - These checks run before cage type/isomer assignment and reject disconnected, pinched, branched, and non-manifold false cages even when `cage.scientific_validation` is `false`.
   - `--cage-scientific-validation on|off` is retained. It now controls only the additional PBC-aware face-planarity RMS, edge-length CV, nonzero projected-area, positive-volume, and volume-centroid geometry path; its default remains `off`.
   - Corrected false positives can reduce cage/isomer counts and their downstream occupancy, hydrate-cluster, GRO, info, and summary records. Ring and half/quasi detection are unchanged; rejected cages can return their rings/patches to ownership-filtered free outputs.

6. Verification
   - Configuration tests cover every mode's engine, graph, ring sizes, worker fraction, cluster state, exact default output order, `sqq-render` implication, and `cpp` default exclusion of `cage-gro`.
   - Synthetic LAMMPS DATA/dump tests cover shuffled atom rows, stable atom mapping, nm/ps conversion, changing boxes, frame stride, and both serial and worker adapters.
   - Annotated-GRO tests cover complete multi-frame blocks, column-69 comments, velocities, nonmembers, membership validation, temporary VMD loading, and resolved graph titles.
   - Real `tests/100.gro` smoke runs cover modes `00`, `50`, `99`, and `cpp`, including default-output presence/absence and explicit CPP `cage-gro`; native version/build checks report `0.3.2`. XTC worker initialization and legacy stride migration have dedicated regression checks.

### Compatibility

- Ring, half/quasi, F3/F4, and ice definitions are unchanged. Mandatory topology validation can remove cage false positives and consequently reduce cage/isomer, occupancy, hydrate-cluster, GRO, info, and summary results. Complete-hydrogen and oxygen-only inputs keep their prior `auto` result; partially mapped water topologies intentionally change from a mixed-quality hydrogen-bond graph to O-O connectivity.
- LAMMPS normalization can change only representation units/order before analysis; an equivalent physical frame is expected to produce the same scientific result within existing floating-point tolerance.
- Mode preset changes and default output changes are intentional. Scripts using removed mode `09` must choose `00`, `50`, `99`, or `cpp`.
- `sqq-cage.gro` requires identical atom identity and order across its successful frames. It is a visualization trajectory, while ordinary classified GRO output remains independently selectable.

## Version 0.3.1

### Short Summary

Version 0.3.1 adds `sqq analyze -m cpp`, a focused C++17 backend for the performance-critical cage workflow. Python remains responsible for the CLI, input/topology readers, configuration, process scheduling, and output writers; the native extension performs graph construction, internal chordless 4/5/6-ring search, generic cage topology and cage-isomer detection, automatic guest occupancy, and F3/F4.

The native mode intentionally does not reproduce the complete SQQ-Py feature surface. Its reports contain only connection diagnostics, cage topology/isomers, occupancy status, selected F3/F4, and the corresponding cage GRO, Markdown, per-table summary CSV, and optional XLSX output. Explicit unsupported requests fail before analysis, and the program never silently falls back to Python. Numeric modes `00`, `09`, `50`, and `99` retain the complete Python pipeline and existing scientific behavior.

The package and native-core version are `0.3.1`, released Jul 19, 2026. Release automation is configured to build platform wheels and a source distribution; this entry does not claim that the release has already been uploaded to PyPI.

### Main Changes

1. Hybrid Python/C++ architecture
   - Added the C++17 source tree under `sqq/core/sqq-cpp/` and the importable native module `sqq.core._sqq_cpp`.
   - Added a Python adapter that converts normalized SQQ frames, waters, guests, pair maps, boxes, and supported configuration into the native data contract, then reconstructs the existing graph/ring/cage/F3F4 result models.
   - The native call releases the Python GIL while one frame is analyzed. Existing process scheduling remains available for independent files and selected trajectory frames.
   - Native-module import or analysis failure is a hard error in mode `cpp`; no automatic SQQ-Py fallback is permitted.

2. Native scientific scope
   - Implemented `auto`, `hbond`, `oo`, and user `pairs` water graphs with deterministic edge ordering and orthorhombic minimum images.
   - Implemented internal canonical chordless-ring search for any nonempty subset of sizes 4, 5, and 6. Rings are retained for cage construction but are not public SQQ-CPP output.
   - Implemented generic Euler-compatible cage growth, report-group filtering, the existing cage labels, optional shell/manifold/geometry scientific validation, and the established hexagonal-face cage-isomer definition.
   - Implemented polyhedron occupancy automatically when selected guest molecules exist. Reports distinguish an analysis with no selected guests (`not evaluated`) from an evaluated cage population with zero occupancy.
   - Implemented independently selectable F3 and F4. F4 without usable water-hydrogen coordinates is unavailable with a warning rather than zero.

3. Mode defaults and supported controls
   - Added `cpp` to `-m` / `--mode`; the command default remains mode `50`.
   - SQQ-CPP defaults are `auto` graph, internal 4/5/6 rings, `f3,f4`, approximately 90% of detected physical cores with one core reserved, and `info,cage-gro,summary-csv` output. XLSX is no longer part of the native default.
   - Compatible controls include input/topology/output/configuration, graph/pair settings, `-s` within 4/5/6, cage report groups and face limit, scientific cage validation, F3/F4 selection, worker count/fraction, process or serial execution, strict/input controls, grouped/flat supported output selection, and `--cage-isomer-rows nonzero|all` for native `summary_csv/cage_isomer.csv` and an optional XLSX isomer sheet.
   - In mode `cpp`, `--order-parameter all` means `f3,f4`; `--output-type gro` means `cage-gro`; `--output-type all` means `info,cage-gro,summary-csv,summary-xlsx`.
   - Added `summary-csv`, which writes each applicable main-summary table as a separate UTF-8-SIG file under `summary_csv/`. It is the CSV equivalent of workbook sheets, not detail output. SQQ-Py supports it but leaves it off by default; SQQ-CPP enables it by default.
   - Added `output.summary_csv_dir` with default `summary_csv`, alongside the retained `output.summary_detail_dir` default `summary_detail`. The two values must be different relative paths inside the output root.
   - Stale CSV cleanup is restricted to known SQQ-generated filenames inside the currently configured summary directories; unknown files and formerly configured custom directories are not removed.
   - Renamed `xlsx` to `summary-xlsx` and `summary-detail` to `summary-detail-csv`, without compatibility aliases. SQQ-Py now defaults to `info,gro,summary-xlsx`, so ordinary detail CSV is no longer written unless selected explicitly. SQQ-CPP does not support `summary-detail-csv`.
   - Resolved cluster search always forces `cluster-gro`. It adds `summary-xlsx` only when neither `summary-csv` nor `summary-xlsx` is selected; an existing `summary-csv` selection remains CSV-only.
   - `--output-type none` disables optional native reports and cage GRO files, but the mandatory `run_config.yaml` is still written.

4. Explicitly unsupported scope
   - SQQ-CPP does not expose public ring results, ring GRO, ring size 7, or shortest-path rings.
   - It does not calculate or output half-cages, quasi-cages, hydrate clusters, ice, Q_l, MCG, or DHOP.
   - VMD, membership/order TSV, `summary-detail-csv`, `cluster-detail`, and other detailed exports remain SQQ-Py features.
   - Thread backend, Python fast closure, and triclinic boxes are unsupported.
   - Explicit incompatible CLI options and nondefault incompatible configuration values are collected into clear validation errors instead of being ignored.

5. Compact native reports and main summaries
   - Terminal, main summary, and per-frame Markdown use `SQQ version` followed by `Mode`; numeric modes display as `NN (sqq-py)` and native mode displays as `sqq-cpp`.
   - SQQ-CPP progress omits Python-only half/quasi, cluster, filtering, and ice stages.
   - Per-frame `Frame Information` begins `sqq version`, `mode`, `date & time`, `source`, `frame`, and `time_ps` and omits Python-only analysis sections.
   - The compact native main-summary mapping contains `summary`, `cage`, `cage_isomer`, selected F3/F4 `order_parameter`, and `config`; `failures` is conditional, and `cage_occupancy` is present only when selected guests exist. Default `summary-csv` writes one file per table, while explicit `summary-xlsx` writes the same mapping as workbook sheets.
   - Default structure output is cage GRO only. The Python reader/writer layer preserves standard GRO records and the source box; the SQQ-CPP cage export does not add a synthetic cage-center atom.

6. Build and release packaging
   - Replaced the pure-Python build backend with scikit-build-core plus CMake/pybind11 so source builds compile the C++17 extension.
   - A local CPython 3.12 Windows x86_64 wheel was built, installed into an isolated target, and imported successfully. The wheel contains the native `.pyd` and omits the C++ source tree.
   - The source distribution contains the CMake, header, and C++ source files required for an explicit local build.
   - Release CI builds and tests precompiled wheels for CPython 3.10-3.14 on Windows x86_64, Linux x86_64, macOS x86_64, and macOS arm64, then builds a source distribution. Installing a matching wheel does not compile C++ on the user's machine; an explicit source build requires CMake 3.20 or newer and a C++17 toolchain.
   - Native build products, CMake/Ninja state, wheels, source archives, and local test outputs remain ignored; handwritten `.cpp`, `.hpp`, and `CMakeLists.txt` files remain tracked.

7. Verification
   - GCC 16, CMake, and Ninja completed a clean native build; the native module and installed wheel reported core version `0.3.1`.
   - Random parity covered 100 graph/ring cases, 40 random frames in each of `oo`, `hbond`, and `auto`, and 50 random F3/F4 frames. Graph edges and canonical rings matched exactly; F3/F4 matched within `2e-14`.
   - Cube-cage tests covered topology, scientific geometry validation, and occupancy against the Python reference.
   - The real `tests/100.gro` frame contains 11,104 atoms, 2,176 waters, and 384 guests. C++ and Python matched exactly for 4,322 graph edges; 2,499 rings (45 four-rings, 2,147 five-rings, and 307 six-rings); 339 cages across 16 types by type, water membership, and face rings; all 339 cage-isomer labels; and all 339 occupancy assignments, including 315 occupied cages.
   - All 2,176 F3 values matched exactly. All 2,176 F4 values passed tolerance with maximum absolute difference `4.44e-16`.
   - On that frame, the supported native core took about 0.5673 s versus 10.0967 s for the equivalent Python core, approximately 17.8 times faster. This is a core-path benchmark, not a guarantee for total runs, which also include input and output time.
   - The installed-wheel end-to-end run on the same frame completed in about 0.9 s and produced compact info, main-summary, and cage GRO outputs. Output-format tests cover default per-table CSV and explicit XLSX separately.
   - The current external regression suite passed 151 tests plus five unittest subtests under the 0.3.1 output contract.

### Compatibility

- Numeric SQQ-Py modes retain their graph, ring, patch, cage, cluster, occupancy, order-parameter, and ice behavior. The output selector names and defaults intentionally change as documented above. Selecting `-m cpp` is an explicit opt-in to a reduced backend and compact schema.
- There is no `-m c` alias. Scripts must use exactly `-m cpp`.
- Scientific definitions for the supported graph/ring/cage/isomer/occupancy/F3/F4 path are aligned with SQQ-Py. Native floating-point reductions are compared with tolerance where bitwise identity is not portable.
- Python-only options are not accepted as no-ops in mode `cpp`; explicit incompatible requests fail. Full configurations may retain unrelated default sections, but incompatible nondefault requests are rejected.
- SQQ-CPP supports orthorhombic or non-periodic boxes only and never falls back to the Python engine.
- Consumers must not expect ring, half/quasi, cluster, ice, hydrate-order, VMD, TSV, or `summary-detail-csv` records from SQQ-CPP. Use a numeric mode when those outputs are required.

## Version 0.2.10

### Short Summary

Per-frame reports now record the selected mode directly and expand the Ring table to show both total primitive rings and final free rings for every reported size. These are presentation-only changes.

Version 0.2.10 restores a compact hydrate-cluster hierarchy to each selected per-frame `*_info.md` report when the resolved cluster-search state is on. Mode `09` therefore reports cluster information by default, while `--find-cluster off` suppresses both the search and the section. The report summarizes unique cluster cages, sI/sII/sH domains, boundary cages, unresolved cages, and isolated cages without restoring the verbose pre-0.2.8 detail sections. Hydrate topology, phase classification, boundary assignment, and every other scientific result are unchanged.

### Main Changes

1. Resolved cluster state in per-frame info
   - `Frame Information` records `find_cluster` as `on` or `off`.
   - `Hydrate Cluster` is written only when cluster search resolves to on and `info` belongs to the effective output selection.
   - `-m 09` and `-m 00` include the section by default. `-m 09 --find-cluster off` omits it, while `-m 50 --find-cluster on` includes it.
   - Cluster search still forces `xlsx` and `cluster-gro`, but does not force `info`; `--find-cluster on --output-type none` therefore writes no `*_info.md` file.

2. Compact hierarchy
   - Reported clusters are listed sequentially as `cluster_00001`, `cluster_00002`, and so on.
   - Each cluster row reports its unique cage count. Child rows show sI/sII/sH domains, generic boundary, and compact unclassified topology; each child is further divided by cage type.
   - The compact `unclassified` row is the deduplicated unresolved set: stored `ambiguous_cage_ids` and `unclassified_cage_ids` plus any uncategorized residual cluster cages. This is display-only; the workbook and cluster-detail CSV retain their separate ambiguous and unclassified fields.
   - Zero-count categories are omitted. `isolated` appears once as the final top-level row and is not divided by cage type.
   - Child counts conserve their parent count, and cluster counts use unique cage IDs rather than water-coordinate unions.

3. Detail ownership
   - Exact cage IDs, seeds, confidence, domain adjacency, and other verbose records remain in `summary_detail/hydrate_domain.csv` and `summary_detail/hydrate_cluster_detail.csv` when `cluster-detail` is selected.
   - `summary.xlsx` retains the separate classified, boundary, ambiguous, and unclassified cluster fields and the existing plotting-oriented schema.

4. Mode and documentation alignment
   - Every `*_info.md` Frame Information table records the selected preset after `time_ps`, using the same two-digit code and label as the terminal and workbook, for example `09 (rigorous-performance)`.
   - The per-frame Ring table now reports `ring size | total | free` and sums both numeric columns. `total` is the primitive-ring population; `free` excludes rings owned by final half-cage, quasi-cage, or closed-cage output.
   - The README mode table explicitly records graph mode, ring sizes, automatic worker fraction, and initial cluster state for modes `00`, `09`, `50`, and `99`.
   - Cluster-state precedence is documented as `--find-cluster` over `hydrate_cluster.enabled` in `config.yaml` over the mode preset. Mode `50` remains the command default.

5. Package version and verification
   - Updated package and root version output to `0.2.10`, released Jul 19, 2026.
   - Regression coverage checks mode/config/CLI precedence, Info mode ordering, total/free ring conservation, conditional cluster-info creation, multiple clusters, sI/sII/sH domains, compact unresolved counts, zero omission, isolated placement, and cage-count conservation.

### Compatibility

- Ring, half-cage, quasi-cage, closed-cage, hydrate-domain, boundary, occupancy, F3/F4/Q_l, MCG/DHOP, and ice algorithms and values are unchanged.
- Existing XLSX, detail-CSV, and cluster-GRO scientific schemas are unchanged.
- Every generated `*_info.md` gains the mode row and expanded Ring table. The compact Hydrate Cluster hierarchy remains conditional on resolved cluster search being on; output selections without `info` still create no Markdown report.

## Version 0.2.9

### Short Summary

Version 0.2.9 replaces overlapping phase/boundary labels with one mutually exclusive hydrate-cluster partition. Final sI, sII, and sH domain cages remain classified phase cages; the generic boundary contains only non-domain cages in the first complete shared-face layer outside a final phase domain. Direct phase-phase contacts no longer relabel either endpoint, boundary membership does not propagate beyond the first external layer, and the former sI/sII/sH-boundary, transition, and interface-context categories are removed. Enabled cluster search now also forces native per-frame sI/sII/sH/boundary GRO views together with XLSX output. Phase seeds and domain expansion are unchanged, but boundary IDs, cluster-summary schemas, and cluster output files intentionally change from 0.2.8.

### Main Changes

1. Mutually exclusive cluster categories
   - Every cage in a reported cluster belongs to exactly one of `classified_cage_ids`, `boundary_cage_ids`, `ambiguous_cage_ids`, or `unclassified_cage_ids`.
   - `classified_cage_ids` remains the union of exclusive final sI, sII, and sH domains.
   - Boundary, ambiguous, and residual unclassified cages are selected only after the final domains are frozen.
   - The four category counts sum to the cluster's unique `cage_count`.

2. Generic external first-layer boundary
   - A boundary cage must be outside every final phase domain and share a complete cage face with at least one domain cage.
   - Only the non-domain cage is marked. Its contacted domain neighbors retain only their sI, sII, or sH identity.
   - A direct contact between different phase domains does not create a boundary cage by itself and does not relabel either endpoint.
   - Search stops at the first external non-phase layer; another non-domain graph step is not added automatically.
   - A non-domain cage touching multiple phase domains remains one generic boundary cage.

3. Removed overlap categories
   - Removed `sI-boundary`, `sII-boundary`, `sH-boundary`, phase-boundary context labels, and transition-cage membership.
   - Removed the old phase-specific, classified/unclassified/ambiguous-boundary, transition, and interface-context report fields.
   - Competing phase claims outside the boundary remain ambiguous; all other residual cluster cages remain unclassified.

4. Workbook and cluster-detail reporting
   - The `hydrate_cluster` workbook sheet now reports `classified_cage_count`, `boundary_cage_count`, `ambiguous_cage_count`, and `unclassified_cage_count`.
   - `hydrate_cluster_detail.csv` exposes the four corresponding cage-ID groups and adds `boundary_composition`.
   - `hydrate_domain.csv` names direct external adjacency as `external_boundary_contact_count` and `external_boundary_contact_ids`.
   - Domain boundary-contact records remain relationships; they do not assign another scientific category to a cage.

5. Native cluster GRO output
   - Added the search-dependent `cluster-gro` output type. Resolved `--find-cluster on` forces both `cluster-gro` and `xlsx`, even when the requested output selection is `none`.
   - Resolved cluster search off writes no category GRO files. Reusing an output directory removes stale SQQ-generated grouped `hydrate_cluster` directories and flat cluster filenames.
   - Grouped layout writes `<frame>/hydrate_cluster/<frame>_cluster_sI.gro`, `<frame>_cluster_sII.gro`, `<frame>_cluster_sH.gro`, and `<frame>_cluster_boundary.gro`; flat layout places the same filenames at the frame root.
   - Each file aggregates every domain/cluster of its category within the frame. Ambiguous, residual unclassified, isolated, and below-threshold cage IDs are omitted.
   - Export maps exclusive cage IDs to deduplicated complete water molecules only. Guests, CNT atoms, and other non-water molecules are excluded.
   - Missing categories are omitted unless `output.write_empty_files` is enabled.
   - Every exported atom retains its exact original wrapped frame coordinate and every file retains the original box. No category is moved, centered, unwrapped, or independently made whole.
   - Periodic/percolating networks may retain cross-box lines because one single-copy GRO cannot remove every periodic seam. Different category files may share face-water molecules even though their cage IDs are exclusive.

6. Package version and verification
   - Updated `pyproject.toml`, `sqq.__version__`, and root version output to `0.2.9`, released Jul 16, 2026.
   - Unit tests cover mutually exclusive classification, direct phase-phase contact, multi-phase contact through one non-domain cage, first-layer stopping, sH behavior, report schemas, category-count conservation, forced cluster output, grouped/flat paths, stale cleanup, molecule completeness, and exact PBC coordinate/box preservation.
   - The mixed sI/sII real-GRO regression contains one 334-cage main cluster: 260 classified cages (66 sI and 194 sII), 69 boundary cages, 0 ambiguous cages, and 5 residual unclassified cages. Five additional cages are isolated or in below-threshold components. All main-cluster category ID sets are disjoint.

### Compatibility

- Ring, half-cage, quasi-cage, closed-cage, occupancy, F3/F4/Q_l, MCG/DHOP, ice, phase-seed, and phase-domain expansion results are unchanged by this release.
- Boundary cage IDs and every report derived from the former overlapping boundary model can intentionally change.
- Code must no longer expect phase cages inside `boundary_cage_ids`, phase-specific boundary categories, `transition_cage_ids`, or phase-boundary context labels.
- Consumers of `summary.xlsx`, `hydrate_cluster_detail.csv`, or `hydrate_domain.csv` must use the new mutually exclusive count/ID fields and renamed external-contact fields.
- `cluster-gro` is now a canonical output type but requires cluster search. Search on forces it together with XLSX; search off suppresses it and cleans stale generated category files.
- Cluster GRO consumers receive full water molecules in original wrapped coordinates and the original box, not independently unwrapped or centered category structures.
- Neighboring cages may still share face-water coordinates in structure files; mutual exclusivity applies to detected cage IDs, not to the union of their water atoms.

## Version 0.2.8

### Short Summary

Version 0.2.8 separates hydrate phase identity from boundary membership. The first complete cage layer on both sides of a shared-face phase interface can now retain sI, sII, or sH identity while also being recorded as boundary. Boundary propagation stops after one cage-graph step, and summary output distinguishes unique boundary totals, phase-classified boundary cages, unclassified/ambiguous boundary cages, and all single-, two-, and three-phase interface contexts. This release also adds mode `09`, makes cluster-search defaults part of the four mode presets, replaces `--hydrate-cluster` with `--find-cluster`, and replaces negative output suppression with positive `--output-type` selection. The removed CLI and YAML output selectors have no compatibility aliases or migration. Ring, patch, cage, occupancy, order-parameter, and ice definitions are unchanged; hydrate boundary membership and related reports intentionally change from 0.2.7.

### Main Changes

1. Independent phase and boundary properties
   - Removed the rule that skipped every phase-domain cage during boundary resolution.
   - Removed the definition `boundary = component - classified`.
   - `classified_cage_ids` and `boundary_cage_ids` may now overlap, while each tuple remains internally unique.
   - Cluster `cage_count` continues to count unique cage ids and is not calculated by adding phase and boundary counts.

2. One-layer shared-face boundary
   - A direct shared-face contact between different phase domains marks the complete cage on both sides.
   - A non-domain cage that directly contacts a phase domain and every directly contacted domain cage enter the same boundary layer.
   - Contacted domain phases and retained phase claims produce stable labels in sI, sII, sH order.
   - Supported interface contexts are `sI`, `sII`, `sH`, `sI+sII`, `sI+sH`, `sII+sH`, and `sI+sII+sH`.
   - Expansion stops after the directly contacted cage layer; deeper unclassified cages are not treated as boundary automatically.

3. Domain and cluster semantics
   - Phase domains remain exclusive and use the established strict-seed and compatible-expansion logic.
   - `HydrateDomain.boundary_cage_ids` records external boundary contacts rather than boundary members inside that domain.
   - `transition_cage_ids` is the subset of boundary cages whose interface context contains more than one phase.
   - Non-domain cages retain unclassified or ambiguous phase status independently of boundary membership.

4. Workbook and cluster-detail reporting
   - Added classified, unclassified, and ambiguous boundary counts alongside the unique boundary total.
   - Phase-specific boundary counts now measure boundary cages that retain sI, sII, or sH domain identity.
   - Added `sI_boundary_context_cage_count`, `sII_boundary_context_cage_count`, and `sH_boundary_context_cage_count`; existing multi-phase count columns measure the corresponding multi-phase interface context.
   - Cluster detail records add `boundary_phase_counts` and the phase-specific/unclassified/ambiguous boundary breakdown.
   - Boundary totals remain unique even when a cage retains a phase identity and also belongs to the boundary.

5. Four analysis modes
   - Added mode `09`: `hbond`, 4/5/6-ring search, 90% automatic worker fraction, and cluster search on.
   - Mode `00` remains `hbond`, 4/5/6 rings, and 25% workers, and now defaults cluster search to on.
   - Modes `50` and `99` default cluster search to off. Their graph/ring/worker presets remain `auto`, 5/6, 50% and `oo`, 5/6, 90%, respectively.
   - Mode `50` remains the command default, so an unqualified run has cluster search off.

6. Unified cluster search
   - Replaced `--hydrate-cluster on/off` with `--find-cluster on/off`.
   - Explicit `--find-cluster` overrides `hydrate_cluster.enabled` from the configuration and the selected mode.
   - Enabling cluster search forces `xlsx` into the effective output set and guarantees the per-frame `hydrate_cluster` sheet in `summary.xlsx`.
   - Cluster, domain, and boundary data is no longer copied into per-frame `*_info.md` reports.
   - Output type `cluster-detail` writes `summary_detail/hydrate_domain.csv` and `summary_detail/hydrate_cluster_detail.csv` and is invalid when cluster search is off.

7. Positive output selection
   - Added `--output-type TYPE[,TYPE...]`, which replaces the complete output list. Its default is `info,gro,xlsx,summary-detail`.
   - Canonical types are `info`, `membership-tsv`, `order-tsv`, `vmd`, `gro`, `ring-gro`, `half-gro`, `quasi-gro`, `cage-gro`, `ice-gro`, `xlsx`, `summary-detail`, and `cluster-detail`.
   - `gro` expands to every GRO subtype; `all` selects every type applicable to enabled analyses; `none` selects no optional output. Mandatory `run_config.yaml` remains.
   - Replaced `output.disabled_outputs` with canonical `output.types`. Old YAML is rejected rather than migrated.
   - Removed `--cluster-detail`, `--no-output`, `--write-order-tsv`, and the hidden individual `--no-*` output switches. Together with `--hydrate-cluster`, these old names are no longer accepted.

8. Visualization rule
   - Scientific records retain dual phase/boundary identity.
   - An exclusive three-color rendering should give boundary display priority and subtract boundary cage ids from the sI/sII/sH display sets.
   - Hydrate clusters still do not generate separate GRO files. Coordinate unions cannot encode cage ownership because cages share waters and faces; a custom renderer should use detected cage/ring edges rather than infer cages from rebonded coordinates.

9. Package version and verification
   - Updated `pyproject.toml`, `sqq.__version__`, and root version output to `0.2.8`, released Jul 16, 2026.
   - Added focused boundary, four-mode preset, CLI-priority, positive-output, stale-output cleanup, XLSX-forcing, cluster-detail routing, and removed-argument tests.
   - Passed 132 tests plus five unittest subtests, including all retained and updated 0.2.7 regression coverage.
   - A strict real-GRO smoke run on `sqq_example.gro` completed with zero failures. Its 154 unique boundary cages partitioned into 107 classified plus 47 unclassified cages, and independently into 9 sI-context plus 91 sI+sII-context plus 54 sII-context cages.
   - Additional strict real-GRO runs confirmed that mode `09` with only `cluster-detail` selected forces XLSX and writes exactly the two cluster CSV files, while mode `50` with XLSX only omits both the cluster stage and `hydrate_cluster` sheet.

### Compatibility

- Ring, half-cage, quasi-cage, closed-cage, occupancy, F3/F4/Q_l, MCG/DHOP, and ice results are unchanged by this release.
- Hydrate domain membership uses the same phase claims, but boundary cage ids, transition counts, domain boundary contacts, cluster-detail records, and hydrate-cluster summary columns can intentionally change.
- Code that assumed `classified_cage_ids` and `boundary_cage_ids` were disjoint must switch to set-based unique totals.
- Code that assumed `cluster.cage_count == classified_cage_count + boundary_cage_count` is no longer valid.
- Mode `50` remains the default and therefore preserves the overall cluster-search default of off. Mode `00` now enables cluster search; mode `09` is new.
- Scripts and configurations must replace `--hydrate-cluster` with `--find-cluster`, replace output switches with `--output-type`, and replace `output.disabled_outputs` with `output.types`.
- The removed cluster/output CLI names and old YAML output selector are intentionally rejected without compatibility aliases or migration.
- Enabling cluster search always creates `summary.xlsx`; select `cluster-detail` only when domain and per-cluster CSV records are required.

## Version 0.2.7

### Short Summary

Version 0.2.7 unifies order-parameter selection under `--order-parameter NAME[,NAME...]` and output suppression under `--no-output TYPE[,TYPE...]`. The default descriptor set is now F3/F4 only, while the default disabled-output set is `none`. The release also fixes PBC/input/configuration validation, repeated residue-ID handling, guest occupancy centroids, serial failure handling, hydrate-cluster report-scope coupling, summary-write robustness, and several equivalent hot paths. Ring, cage, and order-parameter definitions are unchanged; corrected guest centroids and cluster scope can intentionally change their corresponding outputs.

### Main Changes

1. Unified order-parameter selector
   - Added `--order-parameter` with comma-separated names `f3`, `f4`, `qN`, `mcg1`, `mcg3`, `dhop35`, and `dhop30`.
   - Added `all`, which expands to `f3,f4,q6,q12,mcg1,mcg3,dhop35,dhop30`.
   - Added `none`, which skips all order-parameter calculations and omits the `order_parameter` workbook sheet.
   - Names are case-normalized, deduplicated, and stored in deterministic order.
   - The explicit CLI selector overrides `order.parameters`; the built-in default is now `[f3, f4]`.

2. Independent calculation and dynamic output
   - F3 and F4 now have independent calculation switches instead of one shared `f3f4_enabled` switch.
   - Each `qN` name directly selects that non-negative Q_l degree; Q_l neighbor mode, cutoff, and fixed-neighbor settings remain separate controls.
   - MCG/DHOP numerical settings remain under `hydrate_order`, while selection belongs only to `order.parameters`.
   - The terminal header/final summary, dashboard, per-frame Markdown, and `run_config.yaml` report the normalized selection.
   - `summary.xlsx/order_parameter` contains only selected columns. Selected but inapplicable MCG values remain `N/A`.
   - Focus mean/count columns are omitted unless `order.focus_waters` contains at least one requested water residue.
   - `--write-order-tsv` writes only selected per-water F3/F4/Q_l columns. MCG/DHOP remain frame-level descriptors, so a hydrate-only selection does not create an empty TSV.

3. Compatibility migration
   - Hidden compatibility options `--no-q`, `-q` / `--q-degree`, `--mcg3`, and `--dhop30` remain accepted in 0.2.7 and emit a deprecation warning.
   - When `--order-parameter` is supplied together with a legacy selector, the unified selector wins.
   - Legacy YAML enable keys are translated when `order.parameters` is absent, allowing older generated configuration files to retain their requested descriptor set.
   - New default configuration files use `order.parameters` and no longer emit the old enable booleans.

4. Workbook cleanup
   - Removed the redundant one-row-per-frame overview sheet named `frame`.
   - Dedicated connection, ring, half-cage, quasi-cage, cage, hydrate-cluster, order-parameter, and ice sheets continue to carry their per-frame data.
   - The dashboard, detail CSV files, `detail_index`, and config sheet are unchanged by this removal.

5. Unified output suppression
   - Added `--no-output` with comma-separated names `info`, `membership-tsv`, `order-tsv`, `vmd`, `gro`, `ring-gro`, `half-gro`, `quasi-gro`, `cage-gro`, `ice-gro`, `xlsx`, and `summary-detail`.
   - The default is `none`, which preserves the established default files. `all` disables every optional output but always retains `run_config.yaml`.
   - Added `output.disabled_outputs: []` as the canonical YAML setting. Explicit `--no-output` replaces the configured list.
   - `gro` supersedes all GRO subtypes. Aliases normalize to canonical names, and repeated names are removed deterministically.
   - Individual `--no-info`, `--no-*-gro`, `--no-xlsx`, and `--no-summary-detail` options remain hidden compatibility aliases for one release and emit a warning.
   - `order-tsv` suppression overrides `--write-order-tsv`; disabling `summary-detail` suppresses optional cluster detail CSVs.
   - Reused output directories remove only known stale files for disabled categories. Empty per-frame directories are removed when every per-frame output is disabled.
   - Terminal, dashboard, and `run_config.yaml` report the normalized disabled-output set.

6. Correctness, reliability, and equivalent performance fixes
   - Fixed `minimum_image()` for zero or partially nonpositive box axes; invalid axes are treated as non-periodic instead of producing NaN.
   - GRO now validates its declared atom count, finite coordinates, mandatory 3/9-value box line, and single-frame structure. Extra non-empty records after the box are rejected. All-zero boxes become non-periodic; triclinic tilt terms are rejected.
   - XTC/TRR frames with non-finite coordinates or non-90-degree angles are rejected explicitly. Invalid trajectory time is recorded as unavailable. XYZ coordinate scaling is configurable through `input.xyz_scale` / `--xyz-scale` with default `0.1`.
   - Occupancy and MCG now share one PBC-aware guest centroid. Guest centers are precomputed once per frame, eliminating repeated cage×guest centroid calculation.
   - Degenerate solid-angle triangles contribute zero, and disconnected topology objects fail explicitly instead of mixing wrapped and unwrapped coordinates.
   - Non-strict standalone serial read errors become failed rows and processing continues. Strict analysis and summary failures update mandatory `run_config.yaml` to `status: failed`.
   - Failed rows are available through `run.failures`, an optional `failures` workbook sheet, and `summary_detail/failures.csv`.
   - Configuration is normalized once before thread dispatch; queued sibling tasks are cancelled on strict thread failure, and parent-side trajectory progress no longer depends only on queue timing.
   - Legacy selector keys are removed after migration, unrelated empty output directories are preserved, and hydrate-only order TSV requests emit a warning.
   - Single-task runs skip physical-core probing, immutable ring size/edge properties are cached, and non-graph Q_l modes reuse deterministic cell-list cutoff pairs.
   - Explicit worker values are now validated even when a run has only one task or uses the serial backend; automatic single-task resolution still avoids probing physical cores.
   - XYZ now validates a nonnegative declared count, exactly that many finite coordinate records, and no extra nonempty records. Multi-frame XYZ must be split before analysis.
   - The common full-orthorhombic `minimum_image()` path is vectorized without boolean advanced-index temporaries. Large cutoff searches can use MDAnalysis compiled candidates, followed by the established exact float64 PBC recheck; fallback cell-list behavior is retained.
   - MDAnalysis trajectory readers cache immutable atom metadata per Universe. Thread scheduling now uses the same bounded `3 * workers` in-flight window as process scheduling.
   - Occupancy now uses one reusable PBC-aware guest-center cell index per frame, exact distance rechecks, batched solid-angle evaluation, and a scalar fallback at the membership boundary. Guest order and non-exclusive overlapping-cage semantics are retained.
   - Cage-grow DFS keeps face counts as a fixed `(n4, n5, n6)` tuple and precomputes target face incidences; target masks, candidate order, closure checks, and pruning semantics are unchanged.
   - DHOP compares valid plane-normal matrices in batches per central O-O bond, with scalar rechecks near 30/35-degree thresholds. F4 reuses cached O-H and graph O-O minimum-image vectors for its dihedral geometry.
   - Water and guest selection now groups contiguous residue blocks in source order, preventing wrapped/repeated five-digit GRO residue IDs from merging distinct molecules. Whitespace GRO fallback parsing also preserves digit-containing residue names such as `TIP3`.
   - Configuration normalization now parses textual booleans explicitly and rejects unsupported modes, non-finite or nonpositive cutoffs/scales, and boolean/fractional/nonpositive integer settings before dispatch.
   - `input.xtc_stride` is validated as a positive integer instead of silently changing zero to one.
   - Hydrate-cluster topology and its detail/domain lookups now use all detected cages. `cage.report_types` / `--cage-size` remains a reporting filter and no longer changes connectivity or phase evidence.

7. Summary-write observability and robust output
   - `write_summary()` now records per-table rows, columns, cells, bytes, CSV/XLSX write time, workbook-format time, final-save time, and total time under `run.summary_write` in mandatory `run_config.yaml`.
   - The final terminal Run Summary adds `Summary write (s)`.
   - `summary.xlsx`, each detail CSV, and `run_config.yaml` are written through same-directory temporary files and atomically replaced only after a successful write. Existing final files remain intact if a new write fails before replacement.
   - Exact quasi-cage isomers are retained as sparse per-frame records until `quasi_cage_isomer.csv` is written; they no longer create a DataFrame column per observed isomer. Composition-level quasi counts and all scientific count values are unchanged.
   - Related detail CSV replacements/removals now commit as one recoverable bundle. Each workbook table is preflight-checked against Excel's 1,048,576-row and 16,384-column limits, so an actionable SQQ error replaces a late pandas traceback for unexpected oversized compact sheets.
   - Data sheets above 200,000 cells or 128 columns retain header style, filter, freeze pane, and fixed widths but skip per-body-cell style/auto-width work. Small sheets retain the established full formatting. No result value or table schema is changed.


8. Verification
   - Added and passed 75 focused local 0.2.7 tests plus five unittest subtests covering the unified selectors, root version flags, PBC, guest centroid, GRO/trajectory/XYZ validation, residue grouping, configuration normalization, hydrate-cluster report-scope independence, strict/non-strict failures, failure artifacts, output cleanup, performance equivalence, and end-to-end CLI paths.
   - The existing four Q_l reference tests and eight cage report-scope tests also pass.
   - A strict real-GRO smoke run with `--order-parameter all` completed with one input and zero failed frames; the workbook contained every selected descriptor and no `frame` sheet.
   - A strict real-GRO run with `--no-output quasi-gro,cage-gro,xlsx` completed with zero failures; info, ring/half/ice GRO, detail CSVs, and `run_config.yaml` remained, while the disabled outputs and their empty directories were absent.
   - The same input was analyzed with an isolated PyPI 0.2.6 baseline. The hbond, ring, half_cage, quasi_cage, cage, and ice sheets matched exactly, and every common F3/F4/Q6/Q12/MCG/DHOP output value matched.
   - After the PBC guest-centroid fix, the real-GRO hbond, ring, half_cage, quasi_cage, cage, order_parameter, and ice sheets still match the pre-fix run exactly. Occupied cages intentionally changed from 251 to 275, and spurious multi-guest compositions disappeared for this boundary-crossing sample.
   - The same all-parameter real run fell from about 27.0 s to 20.8 s despite also writing detail output, primarily from precomputed guest centers and skipped single-task CPU probing.
   - Two-file spawned-process and compatibility-thread smoke runs both completed with `frames_total=2`, `frames_ok=2`, `frames_failed=0`, and final `status=completed`.
   - Python compilation and `git diff --check` pass. Both DOCX files reopen through `python-docx` and pass ZIP/OOXML integrity and required-text checks.
   - Added and passed seven focused performance/output tests covering PBC spatial-index equivalence, scalar versus batched occupancy membership, scalar versus batched DHOP counts, cached versus scalar F4, fixed-count cage pruning, lightweight worksheet formatting, and summary timing/temporary-file cleanup.
   - A real all-parameter `1to2_small_100ns.gro` run matched the pre-optimization hbond, ring, half_cage, quasi_cage, cage, order_parameter, and ice sheets exactly. Its `run.summary_write` reported all output stages separately.

9. Package version and documentation
   - Updated `pyproject.toml` and `sqq.__version__` from `0.2.6` to `0.2.7`.
   - Updated README, developer design documentation, and the English/Chinese design DOCX files for the unified selector and workbook layout.
   - Root `sqq` / `sqq -h` output now places `SQQ version: 0.2.7   Release date: Jul 15, 2026` immediately before `usage:`. Added `sqq -v` and `sqq --version`; each prints only that version line and exits successfully. `analyze` and `init` help retain their prior layout.

### Compatibility

- The 0.2.7 default output intentionally differs from 0.2.6: Q6/Q12, MCG-1, and DHOP35 are no longer calculated unless selected.
- To reproduce the former default descriptor set, use `--order-parameter f3,f4,q6,q12,mcg1,dhop35`.
- Descriptor formulas and cage/ring detection are unchanged. PBC-aware occupancy is intentionally corrected for multi-atom guests crossing a box boundary; wrapped/repeated residue IDs now produce separate source-order molecules.
- Hydrate-cluster classification can change when `--cage-size` previously hid cages required by the topology. Cage report tables/files remain filtered exactly as requested.
- The new occupancy, cage-grow, DHOP, and F4 implementations are result-equivalent optimizations; `run.summary_write`, terminal timing, write robustness, and large-sheet cosmetics do not change scientific values.
- Triclinic input that was previously approximated is now rejected; convert it to orthorhombic form before analysis.
- Plotting scripts that required the removed `frame` sheet should read the dedicated analysis sheets instead.
- Invalid single-frame GRO/XYZ, non-finite coordinates, unsupported configuration modes, and invalid numeric settings now fail early instead of being accepted or coerced.
- New commands should use `--order-parameter`; legacy selection options are scheduled for removal after the compatibility period.
- New output control should use `--no-output`; old individual `--no-*` switches remain hidden for the compatibility period.
- `--no-output all` intentionally retains mandatory `run_config.yaml`.

## Version 0.2.6

### Short Summary

Version 0.2.6 tightens runtime metadata, worker control, and summary-write scalability. `--worker` / `-w` now distinguishes worker counts from CPU fractions by input form, terminal output and the `summary.xlsx` dashboard share the same `SQQ version` and requested/effective `Graph mode` wording, `run_config.yaml` records resolved run metadata while preserving raw configuration values, and `summary.xlsx` keeps quasi-cage reporting compact by moving exact quasi-cage isomers to CSV detail output. Scientific analysis algorithms, coordinates, topology counts, and molecule membership are unchanged from `0.2.5`.

### Main Changes

1. Worker parsing by input form
   - `-w 1` now means exactly one requested worker.
   - `-w 1.0` and `-w 100%` mean 100% of detected physical cores before the reserve-one-core clamp.
   - Decimal values must be in `(0, 1]`, percentages must be in `(0%, 100%]`, and positive integer text remains an explicit worker count.
   - Final workers remain capped by one reserved physical core, task count, and the Windows `ProcessPoolExecutor` limit.

2. Runtime and summary dashboard metadata alignment
   - The terminal Configuration block now includes `SQQ version` and uses labels aligned with the `summary.xlsx` dashboard.
   - After analysis finishes, the terminal prints a final run summary with finish time, duration, `SQQ version`, resolved `Graph mode`, worker policy, backend, and workers.
   - The `summary.xlsx` home sheet uses the same graph-mode display as the terminal final summary.

3. Requested/effective graph-mode display
   - Explicit modes display as `hbond`, `oo`, or `pairs`.
   - Auto mode records its effective connectivity; current releases report heterogeneous topology groups separately rather than combining modes in one display value.
   - Per-frame `*_info.md` adds `graph_mode` while retaining the effective `bond_mode` row.
   - Per-frame `connection_mode` columns are unchanged for plotting compatibility.

4. Resolved run metadata in `run_config.yaml`
   - Raw config values such as `graph.bond_mode: auto` and `parallel.workers: 1.0` are preserved.
   - A `run` block records `sqq_version`, requested/effective graph mode, display graph mode, worker request, worker policy, resolved worker count, backend, and math threads.

5. Compact quasi-cage workbook output
   - The `summary.xlsx` `quasi_cage` sheet now aggregates exact quasi-cage isomers into composition-level columns such as `5r_5²6³`, matching the compact style used by the `cage` sheet.
   - Exact nonzero quasi-cage isomer rows are written to `summary_detail/quasi_cage_isomer.csv` with `frame`, `time_ps`, `quasi_cage_type`, `isomer`, and `count`.
   - The `detail_index` sheet records `quasi_cage_isomer.csv` beside the other generated CSV detail tables.
   - This reduces workbook width and final openpyxl formatting time for long trajectories with many quasi-cage isomers.

6. Package version
   - Updated `pyproject.toml` and `sqq.__version__` from `0.2.5` to `0.2.6`.
   - Updated README, design documentation, and the English/Chinese design DOCX files.

### Compatibility

- Scientific analysis results do not change from `0.2.5`.
- Existing `0.2.5` commands remain compatible except for the clarified `-w 1` behavior: `1` is now one worker, while `1.0` or `100%` is the 100% physical-core fraction.
- `summary.xlsx` dashboard and terminal text change for clarity.
- The `summary.xlsx` `quasi_cage` sheet is intentionally more compact: columns are composition-level quasi-cage types, while exact isomer rows move to `summary_detail/quasi_cage_isomer.csv`.
- `run_config.yaml` gains a `run` metadata block but preserves existing raw config keys.

## Version 0.2.5

### Short Summary

Version 0.2.5 updates runtime usability around worker selection, the `summary.xlsx` home sheet, and single-file stage visibility. The preferred CLI spelling is now `--worker` / `-w`, summary dashboard result rows now report per-frame `min / mean / max`, and interactive serial runs highlight the active stage with bold bright-blue text. Scientific analysis algorithms, per-frame result sheets, coordinates, molecule membership, and topology counts are unchanged from `0.2.4`.

### Main Changes

1. Worker option and physical-core policy
   - Adds the preferred `--worker` / `-w` CLI option.
   - `--worker` accepts `auto`, physical-core fractions such as `50%`, `0.5`, or `1`, and explicit positive integer worker counts such as `4`.
   - Worker resolution uses detected physical cores when possible, reserves one physical core for the operating system, and remains capped by task count and platform limits. A 4-core/8-thread machine therefore resolves `-w 100%` or an overlarge worker request to at most 3 workers.
   - The existing YAML key remains `parallel.workers`, and the old `--workers` CLI spelling is retained as a hidden compatibility alias for existing scripts.

2. Summary dashboard home sheet
   - The first `summary.xlsx` sheet now labels the Configuration version row as `SQQ version` and keeps the config path under `Config file`.
   - The bottom dashboard block is renamed to `Analysis Results (min / mean / max)`.
   - Except for `Frames total / ok / failed`, result rows such as water/guest molecules, ring counts, cage counts, hydrate clusters, and ice-like waters are reported as per-frame min/mean/max rather than cross-frame sums.
   - This changes dashboard presentation only; one-row-per-frame sheets and scientific analysis values are unchanged.

3. Single-file progress highlight
   - Interactive serial progress keeps the compact three-row stage layout and now renders the active stage with ANSI bold plus bright blue (`RGB(0,0,255)`) instead of bold alone.
   - Non-interactive logs and `tqdm` postfix output remain plain text.
   - This changes terminal readability only and does not affect analysis or output files.

4. Package version
   - Updated `pyproject.toml` and `sqq.__version__` from `0.2.4` to `0.2.5`.
   - Updated README, design documentation, and the English/Chinese design DOCX files.

### Compatibility

- Scientific analysis results do not change from `0.2.4`.
- Prefer `--worker` / `-w`; existing `--workers` commands continue to run through the compatibility alias.
- Effective worker counts may resolve lower than older runs because SQQ now reserves one physical core for the system.
- The summary dashboard's result block now reports per-frame min/mean/max instead of cross-frame sums, so dashboard numbers may differ from older dashboards even though the underlying per-frame sheets are unchanged.
- Interactive single-file terminal output now uses color for the active stage; non-interactive text output remains plain.

## Version 0.2.4

### Short Summary

Version 0.2.4 fixes generated GRO compatibility on Windows and other locale-dependent readers, and moves large multi-row summary details out of `summary.xlsx` into CSV files. Structure directory names, filenames, and GRO title lines now use portable ASCII labels, while Markdown and Excel retain readable scientific superscripts. Analysis algorithms, counts, coordinates, and molecule membership are unchanged.

### Bug Fixes

1. Generated GRO files could fail to open in Windows/locale-dependent readers
   - Symptom: generated half-cage, quasi-cage, or cage GRO files could be rejected by tools such as MDAnalysis on Windows even though SQQ's fixed-column audit found valid atom counts, atom records, coordinates, and box lines.
   - Cause: Unicode superscript/subscript structure labels appeared in generated directory names, filenames, and GRO title lines; some readers decoded those bytes through the active system locale, such as GBK, before parsing the file.
   - Fix: generated structure labels and GRO title lines now use portable ASCII forms such as `5^126^2`, `hc_5r_5^5`, and `qc_5r_5^36^2_56566`. Markdown and workbook display labels keep readable scientific notation.

2. Long XTC/TRR runs could fail while writing `summary.xlsx`
   - Symptom: analysis completed all frames, then crashed at final workbook writing with an Excel size error such as `This sheet is too large`, especially for `-s 4,5,6` trajectories with many frames.
   - Cause: multi-row detail tabs, especially `cage_isomer`, expanded one frame into many rows and could exceed Excel's 1,048,576-row sheet limit.
   - Fix: `cage_occupancy`, `cage_isomer`, `hydrate_domain`, and optional `hydrate_cluster_detail` are written as UTF-8-SIG CSV files under `summary_detail/`; `summary.xlsx` keeps a lightweight `detail_index` sheet. `cage_isomer.csv` defaults to nonzero isomer rows plus per-frame totals.

### Main Changes

1. Portable GRO structure labels
   - Converts Unicode display labels that contain superscript/subscript structure notation to ASCII path/title forms, for example `5^126^2`, `hc_5r_5^5`, and `qc_5r_5^36^2_56566`.
   - Applies the conversion to half-cage, quasi-cage, and cage directories and filenames, and sanitizes every generated GRO title line.
   - Keeps atom/residue names, atom membership, coordinates, box vectors, report labels, and workbook labels unchanged.

2. Reader verification
   - The reported failure was reproduced with MDAnalysis on Windows: 10 of 43 generated `1200ns.gro` structure files failed when Unicode superscript/subscript bytes were decoded through the active GBK locale.
   - Before the fix, SQQ's strict fixed-column audit found valid atom counts, 44-character atom records, numeric coordinates, and valid box lines in all 43 files, isolating the failure to Unicode path/title compatibility.
   - After the fix, the 76-test suite passes; regression tests require ASCII-only generated paths/titles and successful GRO re-reading. All 43 files in the complete `1200ns.gro` structure set pass fixed-column validation and MDAnalysis loading.

3. Long-trajectory summary detail CSV output
   - Moves `cage_occupancy`, `cage_isomer`, `hydrate_domain`, and optional `hydrate_cluster_detail` out of the workbook body and writes them as UTF-8-SIG CSV files under `summary_detail/`.
   - Adds a lightweight `detail_index` sheet to `summary.xlsx` with each generated detail table path and dimensions.
   - Makes `cage_isomer.csv` default to observed nonzero isomer rows plus per-frame totals; `--cage-isomer-rows all` or `output.cage_isomer_rows: all` restores the full zero-filled matrix.
   - Prevents long XTC/TRR runs from failing at the final Excel-writing step when a multi-row detail sheet exceeds Excel's 1,048,576-row limit.

4. Package version
   - Updated `pyproject.toml` and `sqq.__version__` from `0.2.3` to `0.2.4`.
   - Updated README, design documentation, and the English/Chinese design DOCX files.

### Compatibility

- Scientific analysis results do not change.
- Generated GRO structure paths change from Unicode display labels to ASCII labels. Scripts that hard-coded the former Unicode paths should update those path strings.
- Source frame names are retained; the compatibility conversion applies to SQQ-generated scientific structure labels and GRO title text.
- `summary.xlsx` no longer contains the multi-row `cage_occupancy`, `cage_isomer`, `hydrate_domain`, or `hydrate_cluster_detail` sheets; these tables are available as CSV files in `summary_detail/` and indexed by `detail_index`.

## Version 0.2.3

### Short Summary

Version 0.2.3 adds true process-based multi-core analysis for independent GRO/XYZ files and selected XTC/TRR frames, accelerates the water graph, ring DFS, bounded quasi-cage growth, cage target pruning, order-parameter calculation, and shared cluster geometry, and retains the established `chordless`/`bounded` default results. It also adds MCG-1 and DHOP35 hydrate-nucleation order parameters by default, with optional MCG-3 and DHOP30 switches. Optional `shortest_path` rings and `exact` quasi-cage growth expose stricter or more complete searches explicitly. The release includes indexed half-cage closure, exact local sH cage-face fingerprints, unified sI/sII/sH domain expansion, and opt-in scientific cage validation. Non-orthogonal/triclinic boxes are not part of this update.

### Parallel and Search Performance

1. Process-based multi-core execution
   - Replaced the default independent-file `ThreadPoolExecutor` path with spawned `ProcessPoolExecutor` workers, so Python ring/quasi/cage loops can execute on separate CPU cores rather than sharing one GIL.
   - The main process alone renders progress and writes the global workbook. Workers receive configuration once, read and write one frame at a time, publish compact stage events through a process queue, and return one summary row.
   - `parallel.backend` defaults to `process`; `thread` remains a compatibility backend and `serial` provides one-process comparison. `--parallel-backend` selects the backend directly.
   - `parallel.math_threads` defaults to `1` and controls inherited OpenMP, OpenBLAS, MKL, Accelerate, NumExpr, and BLIS thread limits to prevent nested oversubscription.
   - Worker resolution uses CPUs available to the current process, the mode fraction, task count, and the Windows process-pool cap. Duplicate case-insensitive standalone file stems are rejected before concurrent output can collide.
   - A single indexed XTC/TRR trajectory can distribute selected raw frame indexes across workers. Every worker opens one private MDAnalysis Universe; coordinate arrays are not serialized from the parent.
   - Process submission uses a rolling queue capped at `3 * workers` tasks. This bounds Future/pickle overhead without reducing concurrency: 100 effective workers can still execute 100 tasks while keeping at most 300 submitted.
   - Selected trajectory indexes are grouped into contiguous batches sized automatically from 1 to 8. Parent and worker MDAnalysis readers are explicitly closed after use.

2. Water graph and ring search
   - Uses MDAnalysis `self_capped_distance` to generate orthorhombic cutoff candidates when available, then rechecks every distance and hydrogen-bond angle with the established float64 SQQ logic. The prior cell list remains the fallback.
   - Pre-sorts graph adjacency once, represents path membership with integer bits, rejects chords while extending the DFS, and removes reverse-direction duplicates before final canonical ordering.
   - `ring.definition: chordless` remains the default. `ring.definition: shortest_path` / `--ring-definition shortest_path` additionally applies the Franzblau all-pairs shortest-path criterion and can therefore change downstream patch/cage results.
   - Shortest-path validation caches each bounded BFS distance map by source and depth for the current frame; acceptance rules are unchanged.

3. Bounded and exact quasi-cage policies
   - `quasi_cage.search_policy: bounded` remains the default and preserves the established candidate limits and large-frontier representation.
   - L1 candidate lists now use precomputed adjacent-list compatibility and forward checking; repeated distance, expansion, geometry, growth-edge, and adjacency work is cached per frame.
   - Patch subset filtering uses ring-to-patch inverted indexes instead of scanning every pair.
   - `quasi_cage.search_policy: exact` / `--quasi-search-policy exact` enumerates connected outer-layer subsets up to `max_rings_per_layer` and preserves distinct `(patch, frontier)` states. It can add L2/L3 half-layers that bounded local neighborhoods do not represent.
   - Candidate, wall-combination, and layer-state limits now add explicit frame warnings instead of truncating silently.
   - Connected-subset, patch, and frontier identities use integer masks internally while preserving the existing deterministic traversal and output order.

4. Cage target and edge-state pruning
   - Each grow state carries the cage compositions still compatible with its 4/5/6 face counts; branches that fit no single target stop immediately instead of surviving under merged per-size maxima.
   - Face membership, edge-used-once, and edge-used-twice state is represented with integer bitsets. Adding a face promotes shared edges without copying a complete edge-count dictionary.
   - Edge-to-ring choices and compatible target compositions are also represented as bitmasks. Remaining face-edge incidence and parity provide exact necessary-condition pruning before a branch is expanded.
   - The minimum-remaining-value boundary-edge rule and deterministic candidate ranking are retained. Exceeding `cage.max_boundary_candidates` is reported as a frame warning.

5. Shared hydrate-cluster geometry and active guest centers
   - Ring plane centers/normals can be cached in the shared `RingTopologyIndex` and reused by hydrate-cluster shared-face resolution; sI/sII/sH fingerprints and growth rules are unchanged.
   - The cluster/domain hierarchy follows the HTR+ cage-graph concept (DOI 10.1088/1361-648X/ad52df) while retaining SQQ's explicit labelled-face fingerprints, strict seeds, and deterministic boundary rules.
   - `guest.center_mode` is now active: `center_atom`/`auto` uses a configured center atom when present and falls back to the residue centroid; `centroid` always uses the residue centroid.
   - Historical no-op defaults `ring.primitive` and `quasi_cage.mode` are no longer emitted. Explicit behavior is controlled by `ring.definition` and `quasi_cage.search_policy`.

6. Equivalent order and geometry calculation
   - F3 and graph-mode Q_l reuse one PBC-aware graph-neighbor vector cache. Cutoff/nearest/LAMMPS Q_l candidates are built once per pair, and every requested degree shares normalized vectors and spherical angles.
   - Spherical-harmonic normalization constants are cached. When both ring normals and scientific face-quality values are required, one SVD supplies both rather than fitting the face twice.

7. Verification
   - Added process policy/spawn integration tests, serial/process row-equivalence coverage, incremental ring and shortest-path tests, exact connected-layer tests, target/edge-budget tests, Q_l cache reference tests, trajectory batching/cleanup tests, and existing cluster/quasi regression coverage.
   - All 70 tests pass. The search/cache-only code completed the local `1200ns.gro` serial run in 18.2 s versus the 26.6 s pre-refinement baseline. The current default run including MCG-1 and DHOP35 completed in about 21.6 s; every overlapping pre-existing analysis column matched the earlier workbook.
   - The scheduling and search-cache refinements add no scientific-value change. The MCG/DHOP addition below intentionally adds `hydrate_order`, two optional CLI switches, and frame-level order-parameter output columns without changing pre-existing graph, ring, half/quasi, cage, cluster, occupancy, F3/F4/Q_l, or ice values.
   - The current implementation intentionally retains the existing orthorhombic box representation. GRO nine-term boxes and non-orthogonal/triclinic minimum-image support remain out of scope.

### MCG and DHOP Hydrate-Nucleation Order Parameters

1. Defaults and controls
   - Added `hydrate_order` configuration. MCG-1 and DHOP35 are enabled by default; MCG-3 and DHOP30 remain off unless enabled with `--mcg3 on` and `--dhop30 on` or YAML.
   - MCG defaults to methane-like residue names `CH4` and `MET`, a 0.90 nm guest-pair cutoff, a 0.60 nm shared-water cutoff, opposing 45-degree cones, and at least five coordinated waters.
   - DHOP uses a dedicated O-O graph with a 0.35 nm default cutoff for the all-atom TIP4P/Ice workflow. The cutoff is configurable, including 0.325 nm for the original mW-water definition. The DHOP35/DHOP30 names refer to angular thresholds.

2. Corrected and bounded implementation
   - MCG accepts five **or more** coordinating waters, builds connectivity only from qualifying MCG edges, and applies MCG-1/MCG-3 as one-pass degree filters before deterministic connected components.
   - DHOP evaluates each undirected central O-O bond once, accumulates the equivalent directed-center counts for both endpoints, accepts counts 11 or 12, applies the three-qualified-neighbor criterion, includes the first neighbor shell, and reports the largest tagged-water component.
   - Orthorhombic-PBC cutoff candidates use deterministic cell lists followed by exact float64 minimum-image checks. Dynamic adjacency sets remove fixed neighbor and atom-index array limits.
   - Configurable residue selection, bounded spatial search, initialized dynamic state, at-least-five-water MCG qualification, and qualifying guest-distance links replace fixed assumptions.

3. Output and compatibility
   - Per-frame `*_info.md` adds `Hydrate Nucleation Order Parameters` immediately after the existing F3/F4/Q_l section, reporting largest cluster size and member type. An unavailable MCG guest selection is `N/A`, distinct from a valid zero-sized cluster.
   - `summary.xlsx` adds `MCG-1` and `DHOP35` to `order_parameter`; `MCG-3` and `DHOP30` columns appear only when enabled.
   - These descriptors are read-only analyses. They do not change the active water graph, rings, half/quasi cages, closed cages, occupancy, cage-based hydrate clusters, F3/F4/Q_l, or ice classification. Existing scientific outputs retain their values; the order-parameter output schema gains the new columns and section.

4. Reference validation
   - On the published companion `panding.gro` sample (300 methane and 3487 water molecules), corrected SQQ geometry gives MCG-1=227, MCG-3=167, DHOP35=1112, and DHOP30=1009 with the 0.35 nm all-atom cutoff.
   - References: Barnes et al., MCG (DOI 10.1063/1.4871898); Knott et al., MCG nucleation coordinate (DOI 10.1021/jp507959q); DeFever and Sarupria, DHOP (DOI 10.1063/1.4996132); Li et al., all-atom hydrate nucleation (DOI 10.1073/pnas.2011755117).

### Main Changes

1. Equivalent quasi-cage search acceleration
   - Reuses the existing graph-edge-to-ring reverse index to construct candidate-ring adjacency from shared bonds instead of repeatedly comparing every candidate-ring pair.
   - Caches ring-center distances used for deterministic candidate ranking.
   - Caches L2/L3 expansion units by the sorted patch and frontier ring identifiers while retaining the existing per-seed state budget and ordered growth rules.
   - Rejects already-seen half-cage or quasi-cage ring sets before PBC unwrapping and patch-center construction, and reuses geometry for identical ring sets within one frame.
   - The compatible default remains `quasi_cage.search_policy: bounded` with `max_layers: 1`; opt-in `exact` is explicit, and no hidden frame-global state cap is introduced.
   - Added focused regression coverage for indexed adjacency, connected growth units, open L2 half-layers, distance/geometry caches, and max-layer behavior. Exact comparison against tag `v0.2.2` matched half/quasi results for `max_layers = 1/2/3`.

2. sH phase topology and domain growth
   - Added strict local sH fingerprints for `5^12`, `4^3 5^6 6^3`, and `5^12 6^8`, keyed by neighboring cage type and shared-face size.
   - The ideal fingerprints distinguish pentagonal `5^12` contacts, square medium-medium contacts, equatorial medium-large hexagonal contacts, and axial large-large hexagonal contacts. Shared-face incidence counts follow the ideal sH cell ratio `3:2:1`.
   - Retained the existing two-anchor composite sH seed as supplemental high-confidence evidence rather than the only sH recognition path.
   - Extended the existing compatible-edge, two-contact growth rule to sH, so all three hydrate phases use the same deterministic expansion and exclusive-domain construction.
   - Added regression coverage for a complete 24-cage synthetic sH face graph while preserving the prior composite-seed test.

3. Shared ring topology and indexed half-cage closure
   - Added one frame-local ring topology index containing `ring_by_id`, locally unwrapped ring centers, `edge_to_ring_ids`, ring adjacency, and a shared symmetric distance cache.
   - Half/quasi and cage analysis now reuse the same topology object instead of rebuilding ring centers and edge incidence independently.
   - Added deterministic indexed closure of connected two-, three-, and four-half-cage combinations. Face-count overflow and edge overuse are pruned before ordinary closed-polyhedron validation.
   - Generic grow remains the normal path and its detections are retained first. Fast closure is skipped when grow finishes within its budgets; if grow reaches a state limit, the recovery path can add a missed standard shell without discarding grow results.
   - `cage.fast_closure` defaults to `true`, `cage.fast_closure_max_states` defaults to `20000`, and `--cage-fast-closure on/off` provides direct comparison control.
   - On `1200ns.gro`, fast closure off/on completed in 32.25/32.35 s and all ten analysis sheets matched exactly; the recovery traversal was skipped because grow finished within budget.

4. Optional scientific cage validation
   - Added PBC-aware SVD face-planarity RMS, cyclic edge-length coefficient of variation, and projected-area measurements.
   - Added edge-connected face-shell and cyclic vertex-link checks to reject disconnected, pinched, or non-manifold shell topology.
   - Added oriented triangle-shell volume validation and tetrahedral volume-centroid calculation.
   - `cage.scientific_validation` defaults to `false` and is enabled with `--cage-scientific-validation on`. Default runs retain the prior topological acceptance and mean-water cage center.
   - When enabled, the explicit defaults are `max_face_planarity_rms_nm: 0.06`, `max_face_edge_cv: 0.35`, and `min_cage_volume_nm3: 1.0e-6`. Enabling the option can remove distorted cages and can change occupancy, ownership-filtered free-ring/free-patch output, or geometry-resolved cluster edges; raw ring/patch search, order, and ice calculations are unchanged.
   - On `1200ns.gro`, enabling the default scientific thresholds reduced accepted cages from 301 to 290 while leaving order-parameter and ice sheets unchanged.

5. Package version
   - Updated `pyproject.toml` and `sqq.__version__` from `0.2.2` to `0.2.3`.
   - Updated current-release references in the README and design documentation.

## Version 0.2.2

### Short Summary

Version 0.2.2 adds optional reported-cage hydrate clusters, geometry-resolved shared-face connectivity, strict local sI/sII/sH phase seeds, per-frame phase-domain expansion and boundary classification, cluster/domain workbook output, compact cluster-aware terminal stage displays, expanded per-frame report metadata, and singular CLI option names.

Comparison baseline: GitHub `pimooni/sqq` tag `v0.1.6` (commit `97996b2`) -> local `0.2.2`.

### Main Changes

1. Hydrate cluster graph
   - Added optional hydrate cluster analysis controlled by `--hydrate-cluster on/off` or `hydrate_cluster.enabled`; it remains off by default.
   - Builds the graph from the final reported cage set, so `--cage-size` controls which cages can enter cluster and phase classification.
   - Connects cages through a complete shared ring face. When more than two detected cages reference one face, ring-plane geometry selects at most one cage on each physical side; without geometry, only an unambiguous two-cage face is accepted.
   - Reports connected components with at least `--cluster-min-cage` cages and counts smaller components as isolated cages.

2. Phase seeds, expansion, and domains
   - Added labelled first-shell fingerprints keyed by neighboring cage type and shared-face size.
   - Added strict sI and sII seed templates for `5^12`, `5^12 6^2`, and `5^12 6^4` environments with a count tolerance of one and no unexpected fingerprint labels.
   - Added conservative composite sH seeds made from two separated `5^12 6^8` anchors, six common `5^12` cages, six `4^3 5^6 6^3` cages, and an adjacent medium-cage bridge between the anchors.
   - Expands sI and sII from strict seed members through compatible labelled edges. A candidate must have a partial compatible fingerprint and at least two accepted phase contacts. sH currently grows only by the union of overlapping strict sH seeds.
   - Collects phase claims independently, then forms deterministic per-frame domains only from cages claimed exclusively by one phase and connected through compatible phase edges. Every domain must contain at least one strict seed anchor.

3. Boundaries and cluster labels
   - Keeps cages with competing phase claims out of exclusive domains and labels supported single-phase or multi-phase boundary cages after domains are formed.
   - Separates multi-phase/interphase boundaries, single-phase boundaries, ambiguous cages, and unclassified cages without forcing a label from cage composition alone.
   - Labels a cluster `sI`, `sII`, or `sH` when all of its domains have one phase, `mixed` when multiple domain types occur, and `unclassified` when no phase domain is found.
   - Domain and cluster identifiers are deterministic within a frame; temporal domain tracking is not implemented.

4. Hydrate cluster output
   - Adds per-frame `Hydrate Cluster`, `Hydrate Cluster Hierarchy`, `Hydrate Cluster Detail`, `Hydrate Domain`, and `Hydrate Boundary` sections when analysis is enabled.
   - The hierarchy table reports cluster, domain, and boundary cage quantities by cage composition; seed counts remain in domain detail rather than a dedicated hierarchy column.
   - Adds `hydrate_cluster` and `hydrate_domain` workbook sheets whenever hydrate analysis is enabled.
   - Adds `--cluster-detail on/off` and `hydrate_cluster.detail`; when enabled, `hydrate_cluster_detail` adds one row per cluster.
   - Public motif output is not generated in 0.2.2. The compatibility return slot and model remain internal/empty, and no `hydrate_motif` sheet or Markdown section is written.
   - Hydrate clusters do not produce additional GRO structure files.

5. Terminal progress display
   - Serial progress now shows the full three-row workflow instead of a single long current-stage phrase: file preparation (`reading`, `settings`, `selecting`), core search (`graph`, `ring`, `half/quasi`, `cage`, optional `cluster`), and post-processing/output (`filtering`, `order`, `ice`, `output`).
   - Interactive serial terminals bold the active stage while keeping `stage / frame / total` timings unchanged; non-interactive postfix output uses the same short stage labels without ANSI styling.
   - Parallel `stage_summary` now uses compact `stage:count` cells instead of wide `|`-separated columns. Each column width is recalculated from the longest current `stage:count` cell in that column, then followed by two spaces.
   - The `cluster` stage is shown only when hydrate cluster analysis is enabled, and it remains at the end of the core-search row. With `--hydrate-cluster off`, the summary omits `cluster` entirely instead of showing `cluster:0`.

6. Frame metadata
   - Per-frame `info.md` Frame Information now starts with `sqq version`, `date & time`, `source`, `frame`, and `time_ps`, followed by bond mode, ring sizes, status, and molecule counts.
   - `date & time` is generated at report-writing time using the local timezone label, and `source` is written as an absolute path without Markdown code quotes.

7. CLI and package metadata
   - Renamed `--quasi-sizes`, `--quasi-base-sizes`, `--quasi-side-sizes`, `--quasi-max-layers`, and `--max-cage-faces` to `--quasi-size`, `--quasi-base-size`, `--quasi-side-size`, `--quasi-max-layer`, and `--max-cage-face`.
   - Existing YAML keys, including `quasi_cage.max_layers` and `cage.max_faces`, remain unchanged.
   - Updated package metadata from `0.1.6` to `0.2.2`.
   - Added hydrate-cluster unit tests covering physical shared-face resolution, ideal phase seeds, incomplete or incorrect fingerprints, expansion, mixed boundaries, separated same-phase domains, output sheets, hierarchy rendering, and CLI settings.

### Compatibility

- With hydrate cluster analysis disabled, the 0.1.6 graph, ring, patch, cage, occupancy, order-parameter, and ice workflow is unchanged.
- Hydrate classification depends on the final cage report scope; excluding a required cage type can prevent the corresponding phase seed or domain from being recognized.
- Phase and boundary assignments are per-frame topological classifications, not temporal grain tracking or crystallographic orientation matching.
- New commands should use the singular long option names. Historical notes retain the option spelling used by the corresponding release.
- Terminal progress text layout changed; analysis results and output file schemas are unaffected by the stage-display update.

## Version 0.1.6

### Short Summary

Version 0.1.6 makes cage reporting follow the selected search scope, adds Q_l order parameters, and improves per-frame cage/isomer readability while keeping the scientific cage acceptance rules unchanged.

### Main Changes

1. Cage report scope now follows `--size` by default
   - Changed the built-in `cage.report_types` value from a fixed cage list to `auto`.
   - With no explicit cage report filter, every detected cage composition allowed by `-s` / `--size` is included in counts, occupancy tables, GRO files, per-frame info, and `summary.xlsx`.
   - For example, `-s 4,5,6` now reports accepted cages containing 4-, 5-, and 6-membered faces instead of silently limiting output to the former 5/6 named set.

2. Cage report groups
   - The documented `--cage-size` values are `auto`, `all`, `I`, `II`, `H`, `HS-I`, `TS-I`, and `I2II`.
   - Group names expand to exact cage compositions and overlapping types are reported once.
   - `-s 4,5,6 --cage-size I,II` reports 4/5/6 rings and quasi-cages while cage output is restricted to 5¹², 5¹²6², and 5¹²6⁴.

3. CLI and documentation correction
   - Removed obsolete concatenated cage-label examples from README and CLI help.
   - Added the complete `--cage-size` value domain and corrected option defaults, aliases, and size-scope descriptions.

4. Q_l order parameters
   - Added local Steinhardt/LAMMPS-style Q_l calculation for water oxygens.
   - Default reported degree list is Q6 and Q12 through `order.q_degree: [6, 12]`.
   - The same interface can report common LAMMPS degrees such as `4,6,8,10,12`.
   - Added Q_l neighbor modes: `graph`, `cutoff`, `nearest`, and `lammps`.
   - Added Q_l settings: `order.q_enabled`, `order.q_degree`, `order.q_neighbor_mode`, `order.q_cutoff_nm`, and `order.q_n_neighbor`.
   - Added CLI overrides: `--no-q`, `-q` / `--q-degree`, `--q-neighbor-mode`, `--q-cutoff`, and `--q-n-neighbor`.

5. Order-parameter output
   - Renamed the workbook `f3f4` sheet to `order_parameter`.
   - The sheet now reports `F3_mean`, `F3_count`, `F4_mean`, `F4_count`, and one mean/count pair for each requested Q_l degree.
   - Per-frame Markdown reports now use an `Order Parameters` section for F3, F4, and Q_l.
   - Added optional per-water `*_order_parameter.tsv` output through `--write-order-tsv` or `output.write_order_tsv`.

6. Per-frame info report readability
   - Merged the previous separate `Cage` and `Cage Isomer` Markdown sections into one `Cage` section.
   - Cage rows now show cage composition as the parent row and structural isomers as synchronized child rows.
   - Added `Quasi Cage Isomer Description` and `Cage Isomer Description` sections to each per-frame `*_info.md` report.
   - Each observed quasi-cage or cage isomer receives its own description row with the observed count.
   - `Cage Occupancy` remains separate because it describes guest assignment rather than cage topology.
   - The global `summary.xlsx` remains plotting-oriented and keeps separate workbook sheets where useful.

7. Documentation and tests
   - Updated README and design documentation for cage report scope, Q_l definitions, neighbor modes, and output layout.
   - Added Q_l reference tests for simple-cubic and tetrahedral bond-vector arrangements plus degree parsing.

8. Package version
   - Updated package metadata from `0.1.5` to `0.1.6`.

### Compatibility

- Cage detection, closure validation, ownership filtering, and search limits are unchanged.
- Use cage groups rather than implementation-specific concatenated labels in new commands and configuration files.
- Runs that relied on the old implicit four-type cage filter should now specify `--cage-size I,II,I2II`.
- The old internal F3/F4 data model is retained for compatibility, but user-facing workbook output now uses `order_parameter`.
- Existing optional `*_f3f4.tsv` output is replaced by `*_order_parameter.tsv` when order TSV output is enabled.
- Q_l is a diagnostic order parameter and does not alter graph construction, ring/cage detection, ownership filtering, guest occupancy, F3/F4, or ice classification.
- Per-frame `*_info.md` cage formatting changed for readability; `summary.xlsx` remains the stable plotting-oriented output.

## Version 0.1.5

### Short Summary

Version 0.1.5 adds diagnostic coordination distributions, named Type H cages, and explicit search/report scopes for rings and cages.

### Main Changes

1. Hydrogen-bond and connectivity coordination diagnostics
   - Added per-frame degree distributions for water nodes: 0, 1, 2, 3, 4, and greater than 4.
   - Added counts, fractions, mean coordination, degree <=2 fraction, four-coordinated fraction, and over-four fraction.
   - The active `hbond`, `oo`, or `pairs` workbook tab now contains the same plotting-friendly diagnostics.
   - Diagnostics read the existing graph only; they do not alter edges or any ring, patch, cage, F3/F4, or ice result.

2. Type H named cages
   - Added named reporting for 5¹²6⁸ and 4³5⁶6³.
   - Added superscript report labels and distinct cage-center atom names for both Type H cages.

3. Separate cage detection and reporting
   - `-s` / `--size` now defines the ring-face sizes searched by ring, quasi-cage, and cage analysis.
   - Cage search generates all trivalent Euler-compatible 4/5/6 face compositions up to `--max-cage-faces` (default 20).
   - `--cage-size` filters reported cage groups; `--cage-size all` reports every detected composition.
   - All detected cages continue to control half-cage, quasi-cage, and free-ring ownership even when their type is not reported.

4. Separate ring detection and reporting
   - Added `--ring-size` and `ring.report_sizes` to filter ring tables and GRO files after detection.
   - The report-size list must be a subset of the search sizes.

5. CLI and configuration cleanup
   - Renamed `--sizes` to `--size`.
   - Replaced the old search-oriented `--ring-sizes` and `--cage-sizes` options with report-oriented `--ring-size` and `--cage-size`.
   - Replaced `--other-cages`, `--no-other-cages`, and `--other-max-faces` with `--cage-size all` and `--max-cage-faces`.
   - Replaced `cage.ring_sizes`, `cage.target_types`, `cage.output_other`, and `cage.other_max_faces` with `cage.report_types` and `cage.max_faces`.

6. Package metadata and terminal labels
   - Added `J. PANG` and `Q. SUN` as package authors and retained `pimooni@gmail.com` as contact email.
   - Terminal graph modes now display readable names while CLI/config identifiers remain `auto`, `hbond`, `oo`, and `pairs`.
   - Retained `-m` as the short form of `--mode`.
   - Updated package version metadata from `0.1.4` to `0.1.5`.

### Compatibility

- Existing graph construction and topology acceptance criteria are unchanged.
- Commands and YAML files using the removed plural/other-cage options must be updated to the new search/report options.
- Cage-network or crystal-domain analysis is intentionally not included in this release.

## Version 0.1.4

### Short Summary

Version 0.1.4 improves CLI help, live per-worker progress, and per-frame Markdown readability. It also broadens the local DOCX ignore rule without changing topology-analysis results or workbook schemas.

### Main Changes

1. Clearer command-line help hierarchy
   - Updated the help description to `SQQ (Shell Quant Qualifier): Python Joint Toolkit for Water-Shell Topology Analysis.`
   - Reduced `sqq` and `sqq -h` to a concise top-level overview with subcommands and quick-start examples.
   - Moved analysis examples, mode descriptions, and output-layout guidance to `sqq analyze -h`.
   - Removed the duplicated manually listed analysis options from the top-level help; argparse remains the authoritative detailed option reference.

2. Live progress for parallel file analysis
   - Added thread-safe per-worker stage reporting for multi-file GRO/XYZ runs.
   - The live panel reports completed, failed, active, and queued files plus total elapsed time.
   - Run metadata now formats time zones with their UTC offset, for example `China Standard Time (+8)`; the full China name is applied only to UTC+8.
   - `stage_summary` always shows all 11 work stages in three logical rows: preparation, topology search, and post-processing/output.
   - Up to six active files show their current stage, stage elapsed time, and file elapsed time; additional active files are summarized.
   - The serial one-worker progress display is unchanged.

3. Clearer per-frame Markdown reports
   - Ring counts now show only configured sizes and use the final free-ring population; cage counts list one topology type per row.
   - Half-cage and quasi-cage labels omit internal prefixes and group isomers below composition totals.
   - The Molecules table now reports both molecule and atom counts in source order.
   - The active network section reports the selected connection type, connection count, and mean connections per water.
   - Cage occupancy now lists cage types by row and exact guest compositions by column in source guest order.
   - Cage isomers now use nested readable labels instead of a wide type-by-isomer matrix.
   - Frame, molecule, active-connection, F3/F4, and ice information is separated into compact sections.
   - `summary.xlsx` remains unchanged with one input file per row in analysis sheets.

4. Code and documentation cleanup
   - Removed obsolete Markdown-report helpers and simplified canonical cage ordering without changing counts.
   - Tightened time-zone alias handling so non-China `CST` offsets retain their original name.
   - Updated README, design documentation, and the English/Chinese DOCX design guides.

5. Broader local-document ignore rule
   - Replaced two filename-specific DOCX ignore entries with the global `*.docx` rule.
   - Design DOCX files remain local and are not included in repository uploads.

6. Version metadata
   - Updated `pyproject.toml` and `sqq.__version__` from `0.1.3` to `0.1.4`.

### Compatibility

- Analysis algorithms, scientific defaults, `summary.xlsx` schemas, mode presets, worker allocation, and bond-mode behavior are unchanged from `0.1.3`. The per-frame Markdown layout and parallel progress reporting changed.
- Existing `sqq analyze` commands and configuration files remain compatible.

## Version 0.1.3

### Short Summary

Version 0.1.3 adds reproducible analysis presets and mode-based file-level worker allocation while keeping quasi-cage layer depth and output selection under explicit user control.

### Main Changes

1. Added analysis mode presets
   - `-m 00`: rigorous hydrogen-bond analysis with 4/5/6 ring and cage faces, unconventional cages enabled, and 25% automatic workers.
   - `-m 50`: standard default using `auto` graph selection, 5/6 faces, standard cages, and 50% automatic workers.
   - `-m 99`: performance screening using O-O connectivity, 5/6 faces, standard cages, and 90% automatic workers.
   - Modes do not change `quasi_cage.max_layers`; all modes retain the L1 default.

2. Unified parallel terminology
   - Replaced `--n-jobs` and `parallel.n_jobs` with `--workers` and `parallel.workers`.
   - Automatic worker counts use the mode CPU fraction and are capped by the number of independent GRO/XYZ files.
   - Single-file and XTC/TRR runs remain serial.

3. CLI and reporting updates
   - Added `-s` as the short alias for `--sizes`.
   - Added `-b` / `--bond-mode {auto,hbond,oo,pairs}` as an explicit graph-mode override.
   - Documented `--no-info` beside `--no-gro` and `--no-xlsx`.
   - Terminal and `summary.xlsx` configuration sections now report the active mode, worker policy, and actual worker count.

4. Project description
   - Standardized the README description as `SQQ: Python Joint Toolkit for Water-Shell Topology Analysis.`

## Version 0.1.2

### Short Summary

Version 0.1.2 is mainly a speed and usability update. The closed-cage rules are unchanged: accepted cages still require every edge to be used exactly twice, `V - E + F = 2`, and target face-count matching.

### Main Changes

1. Faster default quasi-cage search
   - `quasi_cage.max_layers` now defaults to `1`.
   - Routine runs report L1 quasi-cages and standard half-cages by default.
   - L2/L3 dangling outer layers remain available with `quasi_cage.max_layers: 2/3` or `--quasi-max-layers 2/3`.

2. New CLI option
   - Added `--quasi-max-layers N` for temporary layer-depth control without editing `config.yaml`.

3. Faster cage grow search
   - Standard target cages now share one grow pass instead of repeating the DFS separately for `512`, `51262`, `51263`, and `51264`.
   - Boundary growth first uses exact shared-edge topology.
   - The grow step chooses the boundary edge with the fewest addable rings.
   - Ring-center distances are calculated only when candidate truncation is needed.

4. Documentation cleanup
   - Simplified `README.md` for installation, quick start, common options, defaults, and output layout.
   - Kept algorithm details in `docs/design.md`.

5. Report and terminal usability
   - Reworked the first `summary.xlsx` sheet into a dashboard-style run overview.
   - Added live per-frame stage text in the default terminal progress display, such as graph building, ring search, cage search, and output writing.

6. Strict L1 quasi-cage fix
   - Default quasi-cage output now remains strict L1 when `quasi_cage.max_layers = 1`.
   - The special L2 `6^1` check is restricted to the standard `hc_6r_5^6_6^1` half-cage and is no longer reported as a quasi-cage.

## Version 0.1.1

### Short Summary

The core 0.1.1 change is replacing the old `cup` workflow with `half_cage` and `quasi_cage`, while unifying ring, open-patch, and closed-cage search around shared-edge topology lookups.

Comparison baseline: GitHub `pimooni/sqq` 0.1.0 -> local 0.1.1.

### Main Changes

1. Terminology update
   - Removed the old `cup` concept.
   - Current structure hierarchy:

```text
ring -> half_cage -> quasi_cage -> cage
```

2. Added `half_cage` and `quasi_cage`
   - `half_cage` is reserved for standard half-cage patches.
   - `quasi_cage` is used for non-closed cage-like patches.
   - Layer labels now follow L0/L1/L2/L3.
   - L1 must be closed; L2/L3 may be dangling rings.

3. Improved quasi-cage search
   - Candidate rings are found with a shared-edge reverse lookup.
   - `ring CNT` is used only for candidate ordering and pruning.
   - This avoids repeated full-ring scans and makes runtime more stable.

4. Improved cage search
   - Closed cages grow from ring faces along boundary edges.
   - Candidate faces are selected by shared boundary edges first, then ordered by ring-center distance.
   - Accepted cages must satisfy:

```text
each edge is used by exactly two faces
V - E + F = 2
face counts match the target cage type
```

5. Clearer size control
   - `ring` supports 4/5/6/7 and defaults to 5/6.
   - `half_cage` and `quasi_cage` can follow ring sizes, including 4/5/6/7.
   - `cage` supports 4/5/6 and defaults to 5/6. It does not use 7-ring faces.

6. Output layout update
   - Structure files are grouped by class:

```text
ring/
half_cage/
quasi_cage/
cage/
ice/
```

   - `summary.xlsx` has clearer sheet separation.
   - Each frame still writes an `_info.md` file by default.

7. More detailed cage occupancy
   - Empty, occupied, guest-specific, and multi-guest counts are reported.
   - Exact guest-composition labels are supported, for example:

```text
CH4
CH4x2
CH4+CO2
```

8. CLI and config updates
   - Added or improved:

```text
--sizes
--ring-sizes
--quasi-sizes
--quasi-base-sizes
--quasi-side-sizes
--cage-sizes
--other-cages
--no-other-cages
--output-layout
--no-ring-gro
--no-half-cage-gro
--no-quasi-cage-gro
--no-cage-gro
```

9. Documentation updates
   - README now describes the 0.1.1 workflow.
   - Developer design notes are available at `docs/design.md`.
