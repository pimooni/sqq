# SQQ Development Design

SQQ means **Shell Quant Qualifier**. This document records the current implementation logic for developers, so the code and the scientific definitions stay aligned.

## Spatial analysis

SQQ-Py Analyze (`py` and `00`) takes `--pore-analysis off`, `all`, or a comma-separated selection of `psd`, `hydrate-psd`, and `hydrate-saturation`. Analyze accepts `--psd` as an alias for this list. The CLI overrides `pore_analysis.output` in YAML; the default is `[off]`. Legacy `spatial_analysis` YAML remains readable: `hydrate_psd: on` maps to `all`, otherwise `psd: on` maps to `psd`. Media choices are `bulk`, `platelet`, `ball`, and `mix`. `media_resname` selects only the solid skeleton. Spatial analysis requires a positive orthorhombic periodic box.

Analyze saves `psd/psd_state.json` and compressed `geometry_*.npz` per system, even when pore calculation is off. These files preserve frame indices, time, box, candidate medium atoms, and complete-cage ring cycles with unrounded oxygen coordinates. The state is independent of Track, cage-info and render files. Set `pore_analysis.save_state: false` to opt out; inline pore analysis then uses temporary state. Failed Analyze frames are excluded and recorded, not replaced with zero-cage frames.

`sqq psd --source ANALYZE_RESULT [-c YAML] [-o DIRECTORY]` replays the state without reading the original trajectory or recognizing cages again. Use a single system directory when Analyze found multiple systems. The saved settings are the default; an original `off` becomes `all` on replay unless overridden. Explicit YAML fields override saved settings, and CLI options override both. Replay writes only the selected reports and effective configuration into a new output directory, without modifying the source. Inline and replay share the same geometry reader, numerical routine, and CSV writer.

Replay rejects unknown YAML keys and inconsistent saved frame or geometry records rather than silently applying defaults or dropping cages. Optional per-cage spatial values are spooled to disk and joined to cage-info one frame at a time, avoiding trajectory-length growth in this part of the pipeline.

For `platelet`, set `pore_analysis.boundary.axis` and either `wall_nm: [lower, upper]` or `wall`: two mappings with `atomname` and optional `resname`, `resid`, and signed `offset_nm` along the selected axis. The pore is the directed periodic interval from the first effective wall to the second; a planar selector must span at most 0.1 nm along its normal. The two planes are inserted into the integration grid, so analytic slit volume and aperture do not depend on grid spacing. For rough platelets use an atomic boundary and measure sampled open runs along the chosen axis; runs without walls remain unassigned. For `ball` and `mix`, the atomic boundary uses either `radius_nm` (atom names or `resname:atomname` in nm), or the explicitly selected `montmorillonite-tpi` preset with optional overrides. The preset follows Underwood and Bourg, DOI 10.1021/acs.jpcc.9b11197, SI p. 13; it is not automatically applied to other minerals. Local thickness is the largest solid-excluding sphere covering the point, sampled on the periodic grid. Grid spacing, maximum cell count, and histogram bin width are configurable.

Individual cage volumes integrate their actual closed triangulated oxygen-ring shells. Periodic grid quadrature estimates the union of cages and its intersection with the geometric pores; refine `grid_spacing_nm` to check convergence. Open cages are excluded, and invalid shells are reported. The denominator includes the space already occupied by cages. `psd`, `hydrate-psd`, and `hydrate-saturation` write `psd.csv`, `hydrate_psd.csv`, and `hydrate_saturation.csv` respectively. `hydrate-psd` computes its required pore bins without writing `psd.csv` unless selected; selecting only `hydrate-saturation` skips pore sizing. Pore volume is calculated internally, not exported as a separate `porosity.csv`. In `bulk`, `all` writes only `hydrate_saturation.csv`, reporting box fraction and `NA` for pore saturation; explicit PSD requests require a solid medium. `--output-type cage-info` adds spatial columns to the existing per-frame list when hydrate analysis is selected.

`--pore-analysis` controls these tables independently of `--output-type`. `psd.csv` and `hydrate_psd.csv` are wide tables: one row per analyzed frame (`frame_index`, `frame`, `time_ps`) and one column per observed diameter interval in nm, such as `1.0-1.1` for `1.0 ≤ d < 1.1`. The tables share the same columns for a given output group. A PSD cell is pore volume in nm³; a hydrate PSD cell is the percentage of that interval's pore volume covered by hydrate. A missing interval gives `0` in PSD and `NA` in hydrate PSD; `0` in hydrate PSD means a present interval with no hydrate. An `unassigned` column is included when there are pore cells without an assigned diameter. If an entire group has no open grid cells, the PSD tables contain only the frame columns. Readers of the old long tables should now read the diameter columns instead of `bin_id`; per-bin covered volume can be recovered as pore volume × saturation / 100 where saturation is defined.

Bin intervals are half-open. For planar slits the bin-edge tolerance accounts for the magnitude of both wall coordinates and the periodic length, so subtracting translated walls does not move a boundary value to the previous bin. This affects bin assignment only, not wall positions or integration weights.

In `hydrate_saturation.csv`, let H be the union of valid closed cages and P the pore region. `covered_volume_nm3` measures H ∩ P and `solid_overlap_nm3` measures H outside P. `hydrate_pore_saturation%` is 100 × V(H ∩ P) / V(P); `hydrate_box_fraction%` is 100 × V(H) / V(box). Shared cells count once. The mesh sum is not the union volume. Bulk and zero-pore-volume frames have no defined pore saturation. With a positive denominator, no cages means zero; if every detected cage is invalid, fractions are `NA`. Otherwise only valid cages contribute.

With `cage-info`, PSD alone keeps the ordinary cage columns. Hydrate analysis adds spatial columns; without pore sizing, the center diameter is `NA`. The replay runner reuses at most one pore field and invalidates it when the box, selected solid atoms, or spatial settings change.

Local thickness assigns each pore cell to the first covering sphere in descending radius order, using a periodic index of cells that still need a diameter. This preserves the sampled maximum without evaluating every sphere at every cell. For comparisons with other implementations, align the solid radii, probe/accessibility definition, grid and histogram edges: grid-origin shifts can move a narrow peak to a neighboring bin even when the total geometric pore volume agrees.

## Pipeline

Engine values `00` and `py` run the complete SQQ-Py pipeline:

```text
input frames
  -> molecule selection
  -> water graph: hydrogen bond / O-O / user pair map
  -> diagnostic coordination distribution
  -> chordless rings (default) or optional shortest-path rings
  -> optional half_cage and/or quasi_cage open patches
  -> closed cage search and guest occupancy
  -> optional hydrate_cluster analysis from all detected cages
  -> F3/F4/Q_l plus MCG/DHOP order parameters and ice metrics
  -> per-frame outputs, selected main summary format, and optional detail CSV
```

Engine values `99` and `cpp` use the same Python shell around a reduced native frame pipeline:

```text
Python input/config/selection
  -> C++ graph
  -> C++ internal chordless 4/5/6 rings
  -> C++ cage topology, isomer, and automatic occupancy
  -> C++ F3/F4
  -> Python full-frame GRO/XTC/TSV/Tcl renderer, selected cage GRO, info, and summary CSV or optional XLSX
```

In SQQ-Py, the shared water graph is used by ring, half_cage, quasi_cage, cage, selected F3/F4, graph-mode Q_l, and ice analysis. Selected MCG and DHOP descriptors are calculated during the order stage but use dedicated guest/water cutoff graphs because their published definitions are independent of the selected SQQ bond mode. Hydrate_cluster analysis starts after cage detection and uses all detected cage-ring memberships, not the raw water graph or the report-filtered cage list. In both engines, the graph node is the water oxygen. A graph edge is an O-H...O hydrogen bond in `hbond` mode, an O-O neighbor in `oo` mode, or a user-supplied pair in `pairs` mode. Coordination diagnostics read this graph without adding, removing, or capping edges.

### Stacked GRO trajectory input

A single GRO path may contain one frame or repeated complete GRO blocks. Repeated blocks are one trajectory, not a multiple-GRO batch: SQQ streams them in file order, parses physical time from each title `t=` / `time_ps=` token, and applies the same time-selection contract used by XTC/TRR/LAMMPS. Every block must preserve atom count and ordered `(resid, resname, atomname, atomid)` identity. Coordinates, optional velocities, orthorhombic boxes, and text after a semicolon are parsed frame by frame. A GRO used as `--top` must contain exactly one frame.

### Multiple-GRO topology grouping

Grouping is a pre-analysis boundary used only when one invocation contains two or more GRO files; it does not own the later output-layout decision. A single one-frame GRO stays compact, while a stacked GRO and other trajectory-like inputs use the separated layout described below. The pre-scan parses each GRO atom block and builds a deterministic fingerprint from the total atom count plus ordered contiguous residue blocks. Each block contributes its `resname` and ordered `atomname` sequence. GRO title/time text, coordinates, optional velocities, box values, and numeric atom/residue identifiers are deliberately excluded, so renumbered or coordinate-shifted frames of the same molecular topology stay together. Atom order, residue-block order, names, or atom count changes create a different topology group. Groups are assigned `A` through `Z` in first-occurrence order.

One detected topology uses the requested output root directly. Two through 26 topologies use independent `result_A` through `result_Z` roots, each with its own summary, info/GRO trees, four-file `sqq_render/` package, and group `sqq_config_resolved.yaml`; the requested root keeps a batch `sqq_config_resolved.yaml` source-to-group manifest. More than 26 topologies cannot be represented by the fixed letter namespace. In that case the entire invocation switches to information-only output at the requested root: every readable GRO is still analyzed, but all summary, detail, ordinary GRO, and render-package outputs are disabled. The limit is applied before creating partial `result_A`-`result_Z` trees and overrides explicit output selections.

A single GRO topology supplied with `--top` is validated against every GRO input during the same pre-scan. A mismatch is fatal before analysis and reports the exact incompatible source; one topology cannot silently normalize heterogeneous GRO files. For requested `auto` graph mode, SQQ selects `hbond` or `oo` once from a representative frame in each topology group, stores that effective value beside the preserved requested value, and sends the same group configuration to either engine. Thus one group cannot mix graph definitions across its frames.

## Analysis Engines and Workers

The public selector is `-e` / `--engine`. Accepted values are discrete presets rather than a continuous 00-99 scale. Values `00` and `py` select SQQ-Py; values `99` and `cpp` select SQQ-CPP. The command default is `py`; removed value `50` has no alias.

| Engine value | Effective backend | Graph | Search sizes | Auto worker policy | Find cluster | Default output types |
| --- | --- | --- | --- | --- | --- | --- |
| `00` | `sqq-py` | `hbond` | 4/5/6 | 100% | on | `info,sqq-render,summary-csv,summary-detail-csv` |
| `py` | `sqq-py` | `auto` | 4/5/6 | 1 worker | off | `info,sqq-render,summary-csv,summary-detail-csv` |
| `99` | `sqq-cpp` | `hbond` | internal 4/5/6 | 100% | unsupported | `info,sqq-render,summary-csv,summary-detail-csv` |
| `cpp` | `sqq-cpp` | `auto` | internal 4/5/6 | 1 worker | unsupported | `info,sqq-render,summary-csv,summary-detail-csv` |

Preset/configuration application order is:

```text
built-in defaults -> engine preset -> sqq_config.yaml -> retained CLI overrides
```

Each preset owns graph mode, ring sizes, automatic worker policy, initial cluster state, and default output types. YAML and retained CLI values override compatible settings. `quasi_cage.max_layer` and `order_parameter.enabled` remain independent. Engine value `00` enables cluster search; `py` does not. Cluster search populates selected info/main-summary outputs but never adds an unselected output type. No preset includes ordinary, classified, or cluster GRO. `sqq-render` owns one indivisible GRO/XTC/membership-TSV/Tcl package.

Engine values `99` and `cpp` share the SQQ-CPP feature boundary. Both use internal chordless 4/5/6 rings, `f3,f4`, no cluster/quasi/ice analysis, and no silent Python fallback. Value `99` chooses the hbond/100% compatibility preset; `cpp` chooses auto graph with one worker. Neither native preset selects `gro` or `cage-gro` by default. Compatible YAML/CLI overrides remain available; incompatible requests fail before analysis.

Cluster-search precedence is:

```text
--find-cluster > hydrate_cluster.enabled in sqq_config.yaml > engine preset
```

An explicit `-b` / `--bond-mode {auto,hbond,oo,pairs}` overrides YAML `graph.mode` and the preset. `--pair PAIRS.txt` implies pairs mode unless `-b pairs` is already given; it cannot be combined with another explicit bond mode. CLI pair paths resolve from the working directory, while YAML `graph.pair_file` resolves from the user-config directory. `graph.pair_id` owns the identifier convention.

`parallel.worker: auto` follows the selected engine value: `py` and `cpp` resolve to one worker, while `00` and `99` calculate from 100% of detected physical cores, reserve one physical core for the operating system, and cap the result by the number of independent files or selected trajectory frames. Physical-core detection prefers optional `psutil`, then platform probes such as Windows CIM, macOS `sysctl`, or Linux `/proc/cpuinfo`; if physical cores cannot be detected, SQQ falls back to the CPU count visible to the process. `--worker N` / `-w N` overrides the preset using form-based parsing: integer text such as `1`, `4`, or `100` is an explicit worker count; decimal text such as `0.5` or `1.0` and percentages such as `50%` or `100%` are physical-core fractions. Percentages above `100%` and decimal values above `1.0` are rejected. Worker resolution remains capped by task count and the Windows `ProcessPoolExecutor` limit. YAML `parallel.backend` selects `process`, compatibility `thread`, or `serial`.

The public Analyze surface is exactly `-i/--input`, `-t/--top`, `-c/--config`, `-o/--output`, `-e/--engine`, `-w/--worker`, `-dt/--delta-time`, `-b/--bond-mode`, `-s/--size`, `--find-half`, `--find-quasi`, `--find-cluster`, `--order-parameter`, `--pair`, `--output-type`, and `-h/--help`.

The parser reserves migration diagnostics before ordinary unknown-option handling. `--mode VALUE` errors with `--mode has been replaced by --engine` and a `Use: --engine VALUE` line; `-m VALUE` gives the corresponding `-e` prompt. `--pairs FILE` errors with `--pairs has been replaced by --pair` and a `Use: --pair FILE` line. These paths exit with status 2 and never translate the invocation silently.

Former advanced CLI controls live only in canonical YAML: input discovery/strictness/scaling, LAMMPS interpretation, ring reporting/definition, quasi sizes/layers/policy, cage reporting/limits/validation, cluster minimum, Q_l neighbors, pair ID, parallel backend, and output layout/isomer rows. Legacy compatibility spellings `--workers`, `--no-q`, `-q`, `--q-degree`, `--mcg3`, `--dhop30`, and `--topology` are removed; the retained replacements are `--worker`, `--order-parameter`, and `--top` where applicable.

### SQQ-CPP Native Backend

#### Ownership boundary

SQQ-CPP is an in-process compiled backend behind the existing CLI. It is not a standalone executable and does not duplicate file parsing or reporting:

```text
Python
  parse CLI/config
  read GRO/XYZ/XTC/TRR or orthorhombic LAMMPS DATA + dump/DCD
  select waters, guests, and other molecules
  resolve pair identifiers and worker tasks
        |
        v
pybind11 adapter (one normalized frame)
        |
        v
C++17
  graph -> chordless rings -> cages/isomers/occupancy -> F3/F4
        |
        v
Python
  rebuild SQQ models -> compact GRO/XTC/TSV/Tcl package / selected cage GRO / info.md / summary CSV or optional XLSX / sqq_config_resolved.yaml
```

The native binding releases the GIL across the compute call. The `thread` scheduler is deliberately not exposed for SQQ-CPP. `process` and `serial` retain the established independent-file/frame scheduling semantics; one individual frame remains one native task.

#### Input data contract

The Python adapter passes only normalized, index-based data:

- all atom positions in nm as finite Cartesian triples;
- each water's oxygen index and available hydrogen indices;
- each selected guest's residue id/name, atom indices, and optional center atom;
- an optional three-length orthorhombic box, or no box for non-periodic input;
- resolved water-index pair edges for `pairs` mode;
- graph thresholds, selected 4/5/6 ring sizes, cage limits/validation thresholds, occupancy settings, and F3/F4 switches.

The native return mapping contains the effective bond mode, sorted graph edges, canonical internal rings, cages with type/waters/face-ring indices/center/guest indices/isomer, optional per-water F3/F4, and warnings. The adapter reconstructs `GraphResult`, `Ring`, `Cage`, `F3F4Result`, and `FrameResult` objects and assigns deterministic public object IDs. The normal Python writers therefore remain the single owner of file schemas.

#### Native algorithm scope

Graph construction implements the same `auto`, `hbond`, `oo`, and `pairs` definitions used by SQQ-Py. One shared resolver is applied before backend dispatch: `auto` selects `hbond` only when every selected water has at least two hydrogens, selects `oo` only when every selected water has none, and rejects mixed or incomplete hydrogen topology. Thus the public API and CLI cannot choose different automatic graphs. Orthorhombic minimum images and deterministic cell candidates are followed by exact distance/angle checks and stable edge sorting.

Native geometric candidate generation uses one exact cell-list traversal for periodic and non-periodic axes. Cell bins only remove impossible pairs; every retained pair is checked again with the established double-precision minimum-image distance and hydrogen-bond angle rules. The implementation does not impose a nearest-neighbor cap or approximate the cutoff. Ring adjacency and the O-O/O-H vectors reused by F3/F4 are cached within one frame, then discarded with that frame.

Ring search enumerates canonical chordless cycles only for selected sizes 4, 5, and 6. Those rings are returned through the internal contract so cage face membership, isomers, and structure output can reuse the Python models, but SQQ-CPP suppresses public ring tables and ring files.

Cage growth uses the same generated face-composition constraints, Euler-compatible edge/vertex incidence, deterministic state ordering and limits, and closed-shell acceptance rules as the Python reference. Both engines always require an edge-connected, trivalent manifold shell. Optional scientific validation unwraps each ring face independently through its own cyclic edges before applying face-planarity, edge-variation, and projected-area checks; the separately unwrapped complete shell remains the source for positive volume and volume centroid. This prevents one cage-wide PBC image from distorting an individual face and matches the Python validation contract. Cage isomers use the same six-ring face-adjacency signature.

Occupancy is always part of supported cage analysis. With selected guests, candidate centers are tested by the configured polyhedron definition and assigned deterministically. With no selected guests, the report state is `not evaluated`; this is distinct from an evaluated cage set in which every cage is empty. No occupancy CLI switch is added.
Selected native cage GRO files preserve standard atom records and the source box. They contain cage waters and assigned guests without adding the synthetic `CNT` cage-center pseudoatom used by SQQ-Py. Separately, `sqq-render` defaults to the complete normalized input-frame topology and coordinates, including water hydrogens, complete guests, additives, environment/wall components, and other retained atoms. YAML `render.atom_scope: compact` selects the legacy water-oxygen plus complete-guest topology. This Python-owned writer is shared by SQQ-Py and SQQ-CPP and does not change native scientific calculations.

F3 and F4 are independently selectable. F3 uses the active graph. F4 requires usable hydrogen geometry; a frame without it reports no valid F4 values and a warning. `all` expands only to the native supported pair `f3,f4`, and `none` skips the order result.

#### CLI and validation boundary

The shared public CLI remains the compact Analyze surface listed above. Under SQQ-CPP, retained overrides are additionally constrained as follows:

- `-i`, `-t` / `--top`, `-o`, and `-c` retain the shared input/provenance contract;
- `-b auto|hbond|oo|pairs` and `--pair` feed the supported native graph definitions;
- `-s` is restricted to a nonempty subset of 4/5/6;
- `--order-parameter` is restricted to `f3`, `f4`, `f3,f4`, `all`, or `none`;
- `-w` / `--worker` retains the shared worker parser;
- `--find-half`, `--find-quasi`, and `--find-cluster on` are rejected because those searches are not native features.

Advanced native-compatible settings come from YAML: `graph.pair_id`; cage report/face/validation settings; `parallel.backend` restricted to `process|serial`; `output.structure_layout`; `output.cage_isomer_row`; and the output types listed in Output Layout, including shared `cage-info`.

The C++ output normalizer keeps `gro` as the ordinary classified-GRO umbrella. `sqq-render` owns the complete visualization package and `all` maps to every supported native output. Engine values `99` and `cpp` both default to `info,sqq-render,summary-csv,summary-detail-csv`; ordinary/classified GRO remains explicit. Native detail output contains cage occupancy and cage isomer tables. Public ring output, size 7, shortest-path rings, cluster, ice, Q_l/MCG/DHOP, legacy per-frame VMD or TSV output, fast closure, thread backend, and triclinic input are unsupported. Explicit retained-CLI requests outside the engine-neutral half/quasi compatibility rule fail before frames are analyzed. Generic `auto` half/quasi settings resolve off under C++; legacy YAML that explicitly enables those Python-only searches is downgraded with one warning, incompatible half/quasi output types are removed, and the adjustment is recorded in `sqq_config_resolved.yaml`. There is no `-m c` alias and no Python fallback if `_sqq_cpp` cannot be imported or returns an error.

#### Build and wheel architecture

`pyproject.toml` uses scikit-build-core. `sqq/_version.py` is the single release-metadata source: Python imports it, package metadata reads it through the scikit-build-core regex provider, CMake receives or reads the same value, and the compiled core returns the injected `SQQ_VERSION`. CMake builds the pybind11 module `_sqq_cpp` from `sqq/core/sqq_cpp/native/src/` with a C++17 compiler and installs it inside `sqq/core/sqq_cpp/`. The handwritten source and CMake metadata are included in the source distribution but excluded from binary wheels. Native build directories, CMake/Ninja state, extension binaries, wheels, source archives, and local validation output are ignored; source `.cpp`, `.hpp`, and `CMakeLists.txt` files remain version-controlled.

Release CI uses cibuildwheel to compile and import-test CPython 3.10-3.14 wheels for Windows x86_64, Linux x86_64, macOS x86_64, and macOS arm64, and separately builds a source distribution. A user installing a matching wheel receives an already compiled `.pyd` or `.so`; compilation occurs only for an explicit source build. The source path requires CMake 3.20 or newer, Python development headers, a C++17 compiler, and an appropriate platform build tool. Wheel and source-distribution publication are handled separately by the release workflow.

#### Scientific parity contract

SQQ-Py is the regression oracle. Deterministic discrete results must match exactly for the same effective settings: graph edges, canonical ring nodes, cage type/water/face membership, cage-isomer label, and occupancy guest assignment. F3/F4 comparisons permit a small floating-point tolerance because the C++ and Python accumulation implementations are independent.

The native parity baseline established in 0.3.1 includes random graph/ring frames, random F3/F4 frames, synthetic cage/geometry/occupancy cases, package import tests, and a real 11,104-atom frame. On `tests/100.gro`, both engines produced 4,322 edges; 2,499 internal rings (45/2,147/307 for sizes 4/5/6); 339 cages across 16 types with exact water and face membership; 339/339 matching isomers and occupancy assignments; and 315 occupied cages. F3 matched exactly for 2,176 waters, while F4 had maximum absolute difference `4.44e-16`. The native core took about 0.5673 s versus 10.0967 s for the equivalent Python path on that host. This 17.8-fold core-path ratio is a benchmark, not an end-to-end guarantee.

### Process Execution Architecture

For two or more independent GRO/XYZ files, the default execution path is:

```text
main process
  -> normalize config and resolve input order
  -> for multiple GRO files, pre-scan and assign topology groups
  -> validate shared GRO topology and group-local output names
  -> resolve requested auto graph mode once per GRO topology group
  -> create one spawn ProcessPoolExecutor for the complete invocation
  -> initialize each worker once with group configs/output roots/stage queue
  -> maintain a rolling queue of at most 3 * workers tasks
  -> submit (global_index, group_key, group_local_index, path)

worker process
  -> report progress with the global input index
  -> read one frame
  -> select the matching group config and output root
  -> run the ordinary frame pipeline
  -> write group-local info and selected structure output
  -> return (global_index, group_key, group_local_index, summary_row)

main process
  -> consume stage events across every group
  -> reorder rows globally and within each group
  -> finalize each selected group bundle and summary independently
  -> finalize group run configs and the root batch manifest
```

Topology groups are task-routing metadata, not separate serial jobs. One shared worker pool can execute tasks from different groups concurrently. The global index keeps progress and failure reporting stable, while the group-local index controls summary rows and compact render-frame order inside one compatible system.

`spawn` is selected explicitly on macOS, Windows, and Linux. This avoids forking a process after the interactive progress refresh thread exists and gives the same pickling/import contract on every platform. Worker callables and initializers are module-level functions. Only paths, raw trajectory indexes, small event tuples, and summary dictionaries cross process boundaries; atoms, rings, patches, and cages stay worker-local.

While the pool exists, the parent sets the common BLAS/OpenMP thread environment variables to `parallel.math_thread` (default 1). A process-local reentrant lock serializes this environment mutation across concurrent API calls, and optional `threadpoolctl` also limits numerical libraries that were imported earlier. Spawned children inherit the limits before importing NumPy-backed modules. The parent environment is restored after pool shutdown.

For one XTC/TRR or supported LAMMPS trajectory with `-t` / `--top`, the parent reads physical frame times once and resolves `input.delta_time_ps`-selected raw indexes. The requested interval must be at least and an integer multiple of a regular native interval. Each worker initializer opens a private MDAnalysis Universe once, caches immutable atom metadata once, and tasks contain a small contiguous batch of `(ordered_frame_index, raw_frame_index)` pairs. Batch size is `ceil(selected_frames / (4 * workers))`, clamped to 1 through 8. Parent and worker readers are explicitly closed. A stacked GRO is streamed serially; multiple trajectory files and non-process trajectory backends remain serial. SQQ retains an orthorhombic box representation; non-90-degree trajectory angles are detected and rejected instead of being silently approximated.

Both standalone-file and indexed-trajectory process paths, plus the compatibility thread path, maintain at most `3 * workers` submitted tasks and refill the queue as futures complete. This is a bounded submission window, not a worker cap: 100 effective workers retain 100-way execution and at most 300 submitted tasks. It avoids constructing a Future and serializing arguments for every item in a very large input set. Task bookkeeping begins only after `executor.submit` succeeds, and a fatal completion stops refill immediately before queued work is cancelled.

Standalone files whose case-insensitive stems collide inside the same output root are rejected because the stem supplies the per-frame output name. Non-strict serial, thread, and process read failures return failed summary rows; strict failures cancel queued work where possible and propagate to the main process. Indexed trajectory reader failure records the current failed frame and stops that unusable iterator. Parent progress drains and worker emission treat a closed or broken multiprocessing queue as a terminated diagnostics channel rather than replacing the scientific failure. Partly opened trajectory readers are closed on initialization failure, normal completion, and worker teardown. Output order is determined by the original index rather than completion order. Configuration is normalized before dispatch, so thread workers only read the shared mapping.

Terminal and main-summary dashboard metadata share the same display helpers. The requested graph mode is preserved from YAML or retained CLI. Explicit graph modes display as `hbond`, `oo`, or `pairs`. Automatic graph mode is resolved during preflight from the first selected frame before the terminal header or initial resolved YAML is written. If an automatic mode is still unresolved at that boundary, the workflow fails instead of omitting the field or displaying a pending value. A compatible topology therefore displays only `auto -> hbond` or `auto -> oo` in the terminal, per-frame reports, summaries, VMD metadata, and resolved YAML. Multiple-GRO topology groups are resolved independently; when groups differ, the root terminal and manifest list one exact mode per `result_A` ... `result_Z` instead of a pending or mixed placeholder.

Root `sqq` / `sqq -h` output renders the banner and the `SQQ (Shell Quant Qualifier)` product sentence, then `SQQ version: 0.5.7   Release date: Sep 25, 2026 (Mid-Autumn Day)`, then the ordinary `usage:` line. The root command list contains `init`, `analyze`, `track`, and `vmd`. Root `sqq -v` / `sqq --version` exits successfully after printing only that version line. Subcommand help retains the standard argparse layout. Every `sqq analyze` and raw-input `sqq track` invocation prints the SQQ banner before directory creation, output locking, reader initialization, or other preflight work. After the live area is cleared for the completed screen, the same selector-aware banner is printed again above the final summary: ordinary `py`/`cpp` runs use the default artwork, while `-e 00` and `-e 99` retain their dedicated artwork. The version remains in the standard `Configuration` block, so it is not duplicated. Even an early validation failure therefore has a stable first screen.

Analyze and raw-input Track resolve configuration, inputs, topology/group compatibility, LAMMPS mapping, and the execution plan without writing to the requested output path. The output directory, lock, cleanup, and ownership session begin only after this read-only preflight succeeds. Expected configuration, input, I/O, lock, and analysis failures are rendered by the CLI as one `Error: ...` line with exit status 2; setting `SQQ_DEBUG=1` restores the Python traceback for development. A completed run exits with status 0 even when some non-strict frames failed, and with status 1 when every requested frame failed; the final page then shows the first failure in a `Failures` row and refers to `run.failures` in `sqq_config_resolved.yaml`. When SQQ-CPP is selected, the native extension is loaded once during the read-only preflight, so a missing or broken `_sqq_cpp` build fails before any output directory exists.

`sqq init` writes the fixed commented template to `sqq_config.yaml` by default; `sqq init -o NAME.yaml` changes only that destination. It refuses to overwrite an existing file. The template uses `#` section/choices comments and defaults `ring.size` to `[4, 5, 6]`. Analyze does not auto-read a same-named current-directory file when `-c` is omitted. User YAML is never rewritten: relative paths in it resolve from the YAML directory, while CLI paths resolve from the invocation directory. Duplicate mapping keys and unknown public keys are errors. Former inactive keys `output.gro_atom_mode` and `output.context_role`/`context_roles` are removed during legacy migration with both a warning and a recorded adjustment. `output.center_resname` remains active, accepts 1-5 non-whitespace ASCII characters, and supplies the residue name of synthetic ring, half/quasi-cage, and SQQ-Py cage-center records.

Terminal headers combine the effective engine, optional special selector, and version as `SQQ: sqq-py (0.5.7)`, `sqq-cpp (0.5.7)`, `sqq-py-00 (0.5.7)`, or `sqq-cpp-99 (0.5.7)`. Per-frame information and resolved configuration retain their explicit machine-readable engine/version fields.

The mandatory output-root `sqq_config_resolved.yaml` is the authoritative runtime record. It preserves normalized analysis settings and adds final effective metadata: SQQ version, requested `engine`, effective `sqq-py`/`sqq-cpp` backend, input/topology provenance, requested and effective graph modes, requested worker policy and resolved workers, backend/math threads, normalized output types, automatic adjustments, status/error, frame totals, failures, and `summary_write` timing/table dimensions. It is initialized with `status: running` before frame analysis and atomically replaced with `completed` or `failed`; a failed rewrite does not truncate the previous complete file. The detailed `config` worksheet in `summary.xlsx` and `summary/config.csv` are no longer built. Main summaries retain only the compact dashboard Configuration block. `--output-type` and YAML `output.type` are the two output selectors; removed `output.disabled_outputs` configurations are rejected rather than migrated.

Configuration is normalized once before execution. Public YAML uses the canonical top-level `engine` key and singular collection keys (`resname`, `size`, `enabled`, `type`, `worker`, and related forms); order selection lives at `order_parameter.enabled`, and pair settings live at `graph.pair_file` / `graph.pair_id`. The runtime may keep established internal names. Legacy top-level `mode`, `graph.bond_mode`, and `order.parameter` migrate with warnings to `engine`, `graph.mode`, and `order_parameter.enabled`; 0.3.x plural YAML is also migrated on read. Textual booleans use explicit on/off parsing rather than Python truthiness; enum values are canonicalized and rejected when unsupported; cutoffs and scales must be finite and positive where required; counts must be positive integers, while cage state guards accept nonnegative integers with `0` meaning unlimited; physical sampling intervals must be finite and positive. Residue-name lists accept comma-separated text or sequences and are normalized deterministically.

Generic `sqq_config.yaml` files set `half_cage.enabled` and `quasi_cage.enabled` to `auto`. Engine selection occurs before capability normalization: auto resolves on for SQQ-Py and off for SQQ-CPP. With C++, legacy explicit `on` values, quasi layer controls, and half/quasi output requests are converted to inactive effective values with concise warnings and `sqq_config_resolved.yaml` adjustment records. The hard-error boundary is reserved for missing required input or a setting that prevents native cage analysis.

### One-page Terminal Interface

Analyze and Track own one deterministic stdout interface. The banner is followed by compact `Basic Information` and `Configuration`; `Analysis Progress` is added only when the execution plan contains more than one task. Start date, weekday, time, and UTC offset share one `Started` row; resolved input path and format share `Input`; engine/selector/version share `SQQ`; requested-to-effective graph mode and its short reason share `Graph`; ring search/report sizes and definition share `Ring`; and HALF, QUASI, and CLUSTER share `Additional search`. `Profile`, matched-file count, output-layout, `Topology`, routine `Adjustments`, default cage-report scope, quasi policy, and separate worker/backend/thread rows are not printed. An explicit cage restriction remains visible, and `Scientific validation` is presented as `Cage validation`.

SQQ-Py and SQQ-CPP keep their established three-row stage models, with unsupported or disabled stages omitted. An execution plan with exactly one task, including a directory that resolves to one file, has no `Analysis Progress` section, execution row, file row, or one-item progress bar. A multi-item parallel run moves scheduling details into one line that names the effective backend, such as `7 processes x 1 thread [auto; reserve 1 core]` or `4 worker threads x 1 thread [...]` for the thread backend, then shows compact aggregate stage counts, elapsed time, and an active-file table. The first table heading is `active files`, at most five rows are visible, and excess work is summarized in one overflow row. Completed/failed counts appear only in the bottom `Files` or `Frames` bar and are not repeated above it.

The TTY renderer rewrites one fixed live-progress region and skips identical refreshes. Terminal height controls that live-progress detail budget: very short terminals show one compact stage summary and one active file; medium terminals show up to three files; ordinary terminals show up to five. The normal successful completed page targets no more than 35 lines. There is no separate 80-column by 24-row final-results contract. Redirected/captured output contains no ANSI controls or carriage-return redraws and emits one bounded starting progress record instead of streaming repeated checkpoints; the following final-results block owns the final counts and does not repeat a terminal progress bar.

Progress measures frame science only. After the progress region closes, SQQ prints `Writing output files; please wait and do not close SQQ...` once while publishing reports, summary, render, tracking state, and resolved configuration. Warnings are normalized and deduplicated; the final page shows at most one warning preview plus a count directing the user to result files. Fatal failures remain concise error-path output.

### Final Results Page

After every selected output is safely published, an interactive TTY redraws the same page with the retained compact `Basic Information` and `Configuration` sections and replaces only the live region with `Analysis Results` or `Tracking Results`. Redirected/captured streams remain plain append-only text. The result block combines requested/analyzed/successful/failed counts on one `Frames` row and total/analysis/output-writing duration on one `Time` row. `requested` counts every selected frame plus every GRO batch input that failed the read-only pre-scan, so it is never smaller than `analyzed`, whose failed rows include those pre-scan failures. Mean time is shown only when meaningful. A fully successful run omits status, and the result path is not repeated because `Output` already remains at the top. Track source mode displays only imported-state and matching settings that affect Track.

Analyze and Track use one fixed recommendation in the terminal and summary dashboard: `Cages were identified and analyzed using SQQ.` The sentence is plain text, followed by the Publication entry, DOI, and GitHub URL as separate logical lines. The journal title is italicized in Markdown documentation. Detailed completed-feature evidence remains in persistent metadata for reproducibility but no longer lengthens the copy-ready recommendation.

## Configuration Reference

`sqq init` is the authoritative configuration reference. It writes the following commented schema to `sqq_config.yaml`; SQQ refuses to overwrite an existing destination and never auto-loads or rewrites this file. Pass it explicitly with `-c`. The generated names are canonical and singular:

```yaml
schema_version: 0.5.7  # managed by SQQ
engine: py  # choices: py, cpp; compatibility presets: 00, 99

run:
  strict: false  # choices: true, false

input:
  pattern: '*.gro'
  recursive: false
  first_file_time_ps: 0.0
  frame_time_step_ps: 100.0
  delta_time_ps: null
  xyz_scale: 0.1
  lammps:
    unit: real  # choices: real, metal, nano
    timestep: 1.0
    atom_style: full
    coordinate_convention: auto  # choices: auto, x, xs, xu, xsu, unscaled, scaled, unwrapped, scaled_unwrapped
    type_map: {}

component:
  auto_classify: true
  unknown_role: other  # choices: water, guest, additive, environment, other
  unknown_action: warn  # choices: warn, ignore, error
  role_map: {}

additive:
  resname: []

environment:
  resname: []

water:
  resname: [SOL, TIP, WAT, HOH]
  oxygen_name: [OW, O, OH2]
  hydrogen_name: [HW1, HW2, H1, H2, HW, HT1, HT2]

guest:
  resname: [CH4, CO2, MET, ETH]
  center_atom:
    CH4: [C]
    CO2: [C]
    MET: [C]
  center_mode: center_atom  # choices: center_atom, centroid, auto

graph:
  mode: auto  # choices: auto, hbond, oo, pairs
  oo_cutoff_nm: 0.35
  hbond_distance_nm: 0.35
  hbond_angle_deg: 30.0
  pair_file: null
  pair_id: resid  # choices: resid, oxygen_index, atomid

pbc:
  box_mode: orthorhombic

ring:
  size: [4, 5, 6]
  report_size: auto
  chordless: true
  definition: chordless  # choices: chordless, shortest_path

half_cage:
  enabled: auto  # choices: auto, true, false

quasi_cage:
  search_policy: bounded  # choices: bounded, exact
  enabled: auto  # choices: auto, true, false
  base_size: auto
  side_size: auto
  max_combination_per_base: 50000
  max_layer: 1
  max_ring_per_layer: 6
  max_layer_state_per_seed: 200
  max_candidate_per_edge: 4
  max_layer_candidate: 24

cage:
  report_type: auto
  max_face: 20
  enabled: true
  search_mode: grow  # choices: grow, pair, patch_pair
  seed_mode: ring  # choices: ring, patch
  max_state_per_seed: 0
  max_total_state: 0
  max_boundary_candidate: 8
  scientific_validation: false
  max_face_planarity_rms_nm: 0.06
  max_face_edge_cv: 0.35
  min_cage_volume_nm3: 1.0e-06
  occupancy_mode: polyhedron  # choices: polyhedron, center, auto
  occupancy_radius_nm: 0.5

hydrate_cluster:
  enabled: false
  min_cage: 2
  phase_ratio: 0.5  # choices: 0 <= value < 1; strict greater-than
  assignment_rule: majority  # choices: majority, legacy

hydrate_order:
  mcg_guest_resname: [CH4, MET]
  mcg_guest_cutoff_nm: 0.9
  mcg_water_cutoff_nm: 0.6
  mcg_cone_half_angle_deg: 45.0
  mcg_min_water: 5
  dhop_neighbor_cutoff_nm: 0.35
  dhop_planar_count: [11, 12]
  dhop_min_qualified_neighbor: 3

order_parameter:
  enabled: [f3, f4]  # choices: f3, f4, qN, mcg1, mcg3, dhop35, dhop30, all, none
  q_neighbor_mode: graph  # choices: graph, cutoff, nearest, lammps
  q_cutoff_nm: 0.35
  q_n_neighbor: null
  focus_water: []

ice:
  enabled: true
  method: chill
  min_six_ring: 2
  require_four_coord_neighbor: true

output:
  type: [info, sqq-render, summary-csv, summary-detail-csv]
  summary_csv_dir: summary
  cage_isomer_row: nonzero  # choices: nonzero, all
  write_empty_file: false
  structure_layout: grouped  # choices: grouped, flat
  center_resname: CNT

render:
  atom_scope: full  # choices: full, compact

parallel:
  backend: process  # choices: process, thread, serial
  worker: auto
  math_thread: 1

track:
  target: all
  source: null
  min_jaccard: 0.5
  min_shared_fraction: 0.6
  min_shared_water: 3
  max_center_distance_nm: null
  gap_frame: 0
  max_gap_ps: null
  guest_tiebreak: true
  ambiguity_score_margin: 1.0
  near_threshold_tolerance: 0.05

debug:
  use_networkx_check: false
```

Configuration precedence is `built-in defaults -> engine preset -> user YAML -> retained CLI overrides`. Unknown or duplicate YAML keys are errors. Older supported YAML spellings migrate with a warning; generated and resolved configurations always use canonical names. Former advanced CLI controls map to YAML as follows:

| Former CLI setting | Canonical YAML key |
| --- | --- |
| `--pattern`, `--recursive`, `--strict`, `--xyz-scale` | `input.pattern`, `input.recursive`, `run.strict`, `input.xyz_scale` |
| `--lammps-units`, `--lammps-timestep`, `--lammps-atom-style` | `input.lammps.unit`, `input.lammps.timestep`, `input.lammps.atom_style` |
| `--ring-size`, `--ring-definition` | `ring.report_size`, `ring.definition` |
| `--quasi-size`, `--quasi-base-size`, `--quasi-side-size`, `--quasi-max-layer`, `--quasi-search-policy` | `ring.size`; `quasi_cage.base_size`; `quasi_cage.side_size`; `quasi_cage.max_layer`; `quasi_cage.search_policy` |
| `--cage-size`, `--max-cage-face`, `--cage-scientific-validation` | `cage.report_type`, `cage.max_face`, `cage.scientific_validation` |
| `--cluster-min-cage` | `hydrate_cluster.min_cage` |
| `--q-neighbor-mode`, `--q-cutoff`, `--q-n-neighbor` | `order_parameter.q_neighbor_mode`, `order_parameter.q_cutoff_nm`, `order_parameter.q_n_neighbor` |
| `--pair-id`, `--parallel-backend` | `graph.pair_id`, `parallel.backend` |
| `--output-layout`, `--cage-isomer-rows` | `output.structure_layout`, `output.cage_isomer_row` |

`--mode`/`-m` reports that `--engine`/`-e` must be used, and `--pairs` reports that `--pair` must be used. Removed spellings are not hidden aliases. Every completed or failed run writes the effective configuration and resolution record to `sqq_config_resolved.yaml`.

## Modules

SQQ 0.5.7 uses these responsibility boundaries:

```text
sqq/
|-- config/                 defaults, migration, resolution, and validation
|-- models/                 structure, topology, result, order, and tracking contracts
|-- presentation/           shared scientific labels, graph-mode text, occupancy, and citations
|-- core/
|   |-- common/             shared geometry, PBC, and molecule selection
|   |-- sqq_py/             Python cage kernel and Python-only scientific analyses
|   |   `-- order/          F3/F4, Steinhardt Q, MCG, and DHOP
|   |-- sqq_cpp/            Python adapter and native C++17 cage kernel
|   `-- tracking/           matching, snapshots, targets, and temporal statistics
|-- workflow/
|   |-- analyze/            Analyze planning, tracking sink, and command orchestration
|   |-- track/              Track request, precursor, and command orchestration
|   |-- init.py             configuration initialization
|   `-- vmd.py              VMD-package inspection command
|-- runtime/                contracts, dispatcher, tasks, runners, locks, and parallel execution
|-- io/
|   |-- input/              GRO/trajectory/LAMMPS/pair readers and topology grouping
|   |-- output/             GRO writers and output ownership cleanup
|   |-- reporting/          per-frame, aggregate, CSV, XLSX, and Markdown reports
|   |-- render/             Analyze/Track render packages and Python Tcl template
|   `-- tracking/           Track state, tables, membership conversion, and transition network
|-- ui/                     Banner, progress, diagnostics, run headers, and final results
`-- api.py / cli.py        stable Python API and command-line entry point
```

The two cage kernels are peers. `sqq.core.sqq_py.analyze_frame` and `sqq.core.sqq_cpp.analyze_frame` share the normalized `Frame`, selected `Water`/`Guest`, configuration, callback, and `FrameResult` contract. Their documented capabilities remain different; the shared dispatcher applies engine normalization before dispatch and never falls back silently from C++ to Python.

`workflow/init.py`, `workflow/analyze/`, `workflow/track/`, and `workflow/vmd.py` are parallel command entry points. Workflow code owns orchestration and final publication; scientific acceptance remains in `core`, serialization remains in `io`, scheduling remains in `runtime`, shared scientific wording remains in `presentation`, and terminal-only behavior remains in `ui`. The C++17 implementation and pybind11 bindings live below `core/sqq_cpp/native`, so native and Python backends are visibly parallel while wheel builds still compile one `_sqq_cpp` extension.

The shared VMD renderer is stored as a readable raw string in `io/render/tcl_template.py`; no standalone Tcl source file is tracked or packaged. Python supplies the generated manifest, actual filenames, molecule name, and synchronized help body when publishing Analyze or Track scripts. The published render package still contains the ordinary `*.vmd.tcl` file required by VMD, with the same content and command interface as before. `workflow/vmd.py` owns the public `sqq vmd` flow; render discovery, validation, and file generation remain I/O responsibilities.

The public Python surface is `sqq.load_config`, `sqq.read_frames`, and `sqq.analyze_frame`, together with the exported models and typed exceptions. Retired monolithic modules are removed rather than kept as parallel compatibility implementations. Internal callers use the responsibility-specific package paths shown above. Python modules place their descriptive string before any `from __future__` import, so `__doc__` remains available to introspection and generated documentation.

Important implementation modules remain:

- `core/common/{geometry,pbc,selection}.py`: engine-neutral geometry, boundary handling, and molecule selection.
- `core/sqq_py/{graph,ring,ring_topology,components}.py`: water graph, ring search, sparse ring incidence, and deterministic component traversal.
- `core/sqq_py/{half_quasi,cage,phase,ice}.py` and `core/sqq_py/order/`: Python open-patch, cage, phase, ice, and order-parameter analyses.
- `core/sqq_cpp/`: native cage implementation and its Python adapter.
- `core/tracking/{engine,snapshot,spool,targets,statistics}.py`: persistent-ID matching, compact frame state, run-private observation/event spooling, target filtering, events, lifetimes, and the shared `segment_track`/`segment_row` residence segmentation.
- `io/input/{trajectory,lammps,pairs,gro_grouping}.py` and `io/output/`: normalized readers, structure writers, and owned-output cleanup.
- `io/reporting/tables/`: frame records, summary dashboards, detail tables, and table formatting.
- `io/tracking/{state,network,precursor_record}.py`: streamed versioned Track state, materialized and streamed tables, target selection, single- and multi-target persistent membership conversion, directed transition networks, and the run-private precursor records.
- `io/render/{bundle,tracking}.py`: single-pass package finalization with write-time digests, target render discovery, validation, naming, and publication.
- `runtime/{dispatcher,task,runner,session}.py` and `runtime/parallel/`: shared execution boundary and scheduling.
- `ui/{banner,final_results,run_statistics}.py`: terminal artwork, final-page wording, and measured run statistics.

### Stable Python API

`sqq.load_config` accepts a YAML path, a partial mapping, or `None`, performs migration and engine-capability normalization, and returns a `ResolvedConfig` carrying an auditable `ResolutionReport`. The resolved tree is recursively copied and frozen; nested mappings, sequences, and sets cannot be changed through a retained external reference. `ResolvedConfig.to_mutable_dict()` is the explicit isolated-copy boundary used for one analysis invocation. The same SQQ-CPP capability validator is applied to CLI and API configuration, so unsupported ring definitions, sizes, searches, order parameters, output types, or thread scheduling fail or normalize identically. `sqq.read_frames` yields normalized public `Frame` values through the same supported readers used by the CLI. `sqq.analyze_frame` dispatches one `Frame` to the resolved Python or C++ backend and returns the public `FrameResult`. Configuration, input, and analysis failures use distinct exported SQQ exception types. These functions are the supported programmatic interface; workflow, runtime, and I/O modules remain implementation details.

## Input Validation and Coordinate Units

GRO declares coordinates in nm. Each frame requires a title, declared atom count, all corresponding finite atom records, and one separate 3- or 9-value box line. A file may contain one frame or repeated complete blocks; stacked frames must keep identical ordered atom identity. Atom and residue names must be non-empty. Optional velocities are retained, while text after `;` is treated as an annotation and ignored by numeric parsing. An all-zero box is normalized to non-periodic `None`; mixed nonpositive lengths are invalid. A nine-value box is accepted only when all six tilt terms are zero. Nonzero tilt and non-finite values fail fast.

XTC/TRR positions and lengths supplied by MDAnalysis are converted from angstrom to nm. Coordinates and cell angles must be finite, and angles must be 90 degrees within tolerance; triclinic frames are rejected. Non-finite or unparseable trajectory time is retained as unavailable rather than emitted as a numeric time.

LAMMPS trajectories use one shared Python boundary adapter before either engine runs. A LAMMPS DATA topology supplied through `-t` / `--top` is mandatory. The adapter accepts `.dump` / `.lammpstrj` and LAMMPS DCD. A non-empty YAML `input.lammps.type_map` is authoritative. When the map is absent or empty, the adapter derives element candidates from DATA masses/type comments and validates molecule graphs from DATA Bonds. It recognizes one O plus two H joined by two O-H bonds as water, one C plus four H joined by four C-H bonds as all-atom methane, and a clearly carbon-labeled unbonded singleton as a united-atom guest. Other bonded components such as surfactants or walls are retained with deterministic environment/other labels rather than rejected or admitted to the water graph. `component.role_map`, `additive.resname`, and `environment.resname` can override those roles; water and guest recognition remains strict. Valid DATA molecule IDs are retained, or rebuilt from unambiguous bond-connected components when necessary. Every occurrence of one numeric atom type must resolve consistently; ambiguous mixed water/guest roles, insufficient evidence for a requested scientific role, non-unique reconstruction, or ID mismatch fails clearly. The resolved map, component role, and provenance are stored in `sqq_config_resolved.yaml`, per-frame `*_info.md`, and main-summary configuration. DATA atom IDs become SQQ atom IDs, dump rows are restored to stable topology atom-ID order, and `real`, `metal`, or `nano` lengths and times are converted to nm/ps exactly once. The MDAnalysis LAMMPS reader receives an explicit physical frame increment, `dt = settings.timestep * settings.time_to_ps` ps, so its frame times and SQQ sampling metadata use the same unit conversion without emitting the reader-missing-`dt` warning. Every dump frame must declare `pp pp pp` and an orthorhombic cell; DCD cell angles must be 90 degrees. Tilt, mixed/nonperiodic boundaries, `units lj`, duplicate or changing atom-ID sets, and non-finite/nonpositive cells fail before topology analysis. The process scheduler gives each worker a private reader and immutable mapped atom metadata. SQQ-CPP receives the same normalized `Frame` as SQQ-Py and contains no separate LAMMPS parser.

GRO readers preserve optional fixed-width velocities. SQQ annotations after a semicolon are stripped before the ordinary record is parsed, allowing the generated visualization GRO to be read back by SQQ without changing its coordinate, identity, velocity, or box fields.

XYZ has no standard unit or box metadata. Coordinates are multiplied by YAML `input.xyz_scale`; the default `0.1` assumes angstrom input, and `1.0` preserves coordinates already expressed in nm. SQQ accepts exactly one nonnegative declared atom count, exactly that many finite coordinate records, and no extra nonempty records; multi-frame XYZ must be split into files before analysis. XYZ remains non-periodic unless converted to a format carrying a box.


GRO water and guest molecules are grouped by contiguous residue blocks in source order. This preserves separate molecules when five-digit residue numbers wrap or an input reuses a residue ID later in the file. LAMMPS frames instead use resolved molecule IDs: valid DATA molecule IDs are retained, while invalid groupings may be rebuilt deterministically from unambiguous Bonds components. Interleaved dump atom rows therefore still form the correct molecules and molecule inventory. Fixed-column GRO parsing remains primary; the whitespace fallback recognizes digit-containing residue names such as `TIP3` without folding those digits into the residue number.

## Water-Graph Candidate Search

For `hbond` and `oo` modes, graph construction first requests oxygen pairs within `cutoff + 1e-7` from MDAnalysis `self_capped_distance`. MDAnalysis may select brute force, nsgrid, or periodic KD-tree internally. SQQ treats this only as a candidate generator: every pair is sorted deterministically, recomputed with the existing float64 orthorhombic minimum-image function, compared with the exact configured cutoff, and, in `hbond` mode, checked with the established donor-angle test. If the accelerated neighbor API is unavailable or rejects the input, SQQ uses the previous orthorhombic cell list.

This two-stage design prevents float32 candidate-boundary behavior from changing scientific edges while moving the broad neighbor search into compiled code. `pairs` mode bypasses geometric candidate generation. Non-orthogonal boxes are intentionally outside the current model.

## Coordination Diagnostics

The active graph is summarized by water-node degree. Per-frame outputs report degree 0, 1, 2, 3, 4, and greater than 4 as counts and fractions, together with mean coordination, the degree <=2 fraction, the four-coordinated fraction, and the over-four fraction.

The section title follows the resolved graph mode: Hydrogen-Bond Coordination, O-O Connectivity Coordination, or Pair Connectivity Coordination. These values are diagnostic only. They do not modify graph construction, ring/cage detection, F3/F4, Q_l, or ice classification.

## Order Parameters

Order-parameter calculation is selected through one normalized list:

```yaml
order_parameter:
  enabled: [f3, f4]
```

The equivalent CLI is `--order-parameter f3,f4`. Supported names are `f3`, `f4`, any non-negative `qN` degree such as `q6` or `q12`, `mcg1`, `mcg3`, `dhop35`, and `dhop30`. `all` expands to `f3,f4,q6,q12,mcg1,mcg3,dhop35,dhop30`; `none` disables the entire order stage output. Names are deduplicated and stored in canonical order. An explicit CLI list replaces the complete configured list rather than extending it:

```text
--order-parameter > order_parameter.enabled > default [f3, f4]
```

The pre-0.2.7 selectors `--no-q`, `-q` / `--q-degree`, `--mcg3`, and `--dhop30` are removed rather than retained as hidden compatibility options. Descriptor selection is expressed only through retained `--order-parameter` or YAML `order_parameter.enabled`.

F3 and F4 use the active water graph as the neighbor map.

F3 and F4 are independently selectable. If only `f3` is selected, F4 is neither calculated nor written, and conversely for `f4`.

One frame-local graph-vector cache computes each undirected PBC bond vector once and stores both orientations. F3 and graph-mode Q_l share this cache. Other Q_l neighbor modes build the candidate list once per oxygen pair, and all requested degrees reuse the normalized bond vectors and spherical angles. Cached normalization constants remove repeated factorial work. These are calculation-sharing changes only; neighbor selection, accumulation order, thresholds, and reported values are retained.

Q_l is the local Steinhardt/LAMMPS-style bond-orientational order parameter:

```text
Ybar_lm(i) = (1 / Nb(i)) * sum_j Y_lm(theta_ij, phi_ij)
Q_l(i)     = sqrt(4*pi / (2*l + 1) * sum_m |Ybar_lm(i)|^2)
```

The implementation uses unweighted oxygen-neighbor bond vectors and the same rotationally invariant normalization as LAMMPS `compute orientorder/atom`. Q_l is opt-in in 0.2.7: selecting `q6,q12` computes the former default degree pair, while `q4,q6,q8,q10,q12` selects the common LAMMPS degree list.

Neighbor modes:

- `graph` (default): use the active SQQ water graph. In `hbond` mode this gives hydrogen-bond neighbors; in `oo` mode it gives O-O neighbors; in `pairs` mode it follows the user pair map.
- `cutoff`: use all water oxygens within `order_parameter.q_cutoff_nm`.
- `nearest`: use the nearest `order_parameter.q_n_neighbor` water oxygens within `order_parameter.q_cutoff_nm`.
- `lammps`: LAMMPS-compatible cutoff plus fixed-neighbor behavior; if `order_parameter.q_n_neighbor` is null, it defaults to `12`.

The non-graph modes reuse the deterministic orthorhombic/non-periodic cell-list pair search from `sqq/core/sqq_py/spatial.py` rather than scanning every O-O pair. Distances and vectors are still recomputed with the shared float64 minimum-image function and sorted deterministically.

When a fixed neighbor count is active and fewer than that number of neighbors are found inside the cutoff, every requested Q_l value is set to `0.0`, matching LAMMPS behavior. If this shortfall affects at least half of the selected waters in `nearest` or `lammps` mode, SQQ emits one frame-level summary warning with the affected and total counts. The warning does not add neighbors, widen the cutoff, or change any Q_l value. Without a fixed neighbor count, waters with no Q_l neighbors are omitted from the Q_l mean and count.

Q_l is a continuous structural descriptor, not a standalone ice-count classifier. The value is sensitive to the neighbor definition, so SQQ records selected Q_l names and YAML `order_parameter.q_neighbor_mode`, `order_parameter.q_cutoff_nm`, and `order_parameter.q_n_neighbor` settings in `sqq_config_resolved.yaml`, the terminal header, and selected main-summary output. These settings are active only when at least one `qN` parameter is selected.

## Hydrate Nucleation Order Parameters

MCG/DHOP are opt-in frame-local descriptors and are separate from the cage-topology `hydrate_cluster` hierarchy. Selecting `mcg1`, `mcg3`, `dhop35`, or `dhop30` activates only those requested outputs in the existing `order` terminal stage. Their results are stored in `HydrateOrderResult`, where `None` means not applicable and integer zero means that the calculation was applicable but no qualifying component was found. Numerical thresholds remain under `hydrate_order`; descriptor selection belongs only to `order_parameter.enabled`.

### Shared spatial search

`sqq/core/sqq_py/spatial.py` supplies deterministic self- and cross-cutoff pairs. For an orthorhombic box, coordinates are wrapped into cells whose widths are at least the cutoff; only the 27 neighboring cells are inspected. Candidate distances are recomputed in float64 with the same minimum-image function used elsewhere. Pairs are deduplicated and sorted, so process/serial output and tie breaking are stable. Non-periodic input uses the same cell scheme without wrapping. No fixed atom or neighbor array is used.

### MCG-1 and MCG-3

The selected guest set is controlled by `hydrate_order.mcg_guest_resname` (default `CH4`, `MET`). A configured center atom is used when available; otherwise the residue is unwrapped around its first atom before its centroid is calculated. Original guest-list indices are retained for output membership.

For each guest pair A,B within 0.90 nm, candidate water oxygens are the intersection of waters within 0.60 nm of A and B. A water W is mutually coordinated when both conditions hold:

```text
((W-A) . (B-A)) / (|W-A| |B-A|) >= cos(45 degrees)
((W-B) . (A-B)) / (|W-B| |A-B|) >= cos(45 degrees)
```

All vectors use orthorhombic minimum images. A guest edge is accepted when at least `mcg_min_waters` waters satisfy both cones; the default is `>= 5`, not `== 5`. The qualifying edge graph is the only graph used for clustering. MCG-1 keeps nodes whose original qualifying degree is at least one. MCG-3 keeps nodes whose original qualifying degree is at least three. This is a one-pass degree filter, matching the published MCG-N convention; it is not a recursively peeled k-core. Connected components are then measured on the induced qualifying graph. Equal-size components are resolved by lexicographically smallest original guest indices.

When no configured MCG guest residue is present, the value is not applicable (`N/A`). When guests are present but no edge qualifies, the largest cluster is zero.

### DHOP35 and DHOP30

DHOP builds a dedicated oxygen neighbor graph; it does not reuse `hbond`, `oo`, or `pairs` connectivity. The default cutoff is 0.35 nm for the all-atom TIP4P/Ice workflow of Li et al. A YAML value of 0.325 nm reproduces the original mW-water distance definition of DeFever and Sarupria. `35` and `30` denote plane-normal angle limits, not distance cutoffs.

For each undirected central oxygen bond j-k, SQQ combines every neighbor i of j other than k with every neighbor l of k other than j. The reference definition permits i and l to be the same common neighbor; retaining that case reproduces the published companion calculation. The normals are:

```text
n1 = (r_i - r_j) x (r_k - r_j)
n2 = (r_j - r_k) x (r_l - r_k)
cos(theta) = (n1 . n2) / (|n1| |n2|)
```

Zero-area planes are skipped and cosine is clamped to [-1,1]. For one central O-O bond, valid left/right normals are compared as a float64 matrix; values within `1e-12` of either angular threshold are recomputed with the scalar dot-product expression. A qualifying pair increments the planar-event count of both central endpoints, which is equivalent to traversing both directed orientations without duplicate geometric work. DHOP35 uses `theta <= 35 degrees`; optional DHOP30 uses `theta <= 30 degrees` from the same loop. This batching changes allocation and loop overhead only, not the descriptor definition or threshold behavior.

A water is initially qualified when its planar-event count belongs to `dhop_planar_counts` (default 11 or 12). A qualified water becomes a seed when at least three of its O-O neighbors are also qualified. Every seed and its complete first neighbor shell is tagged. The reported DHOP value is the largest connected component of tagged waters in the dedicated O-O graph; ties are deterministic. The transition-state value DHOP35=57 reported for one Li et al. system is not hard-coded.

References: Barnes et al. (DOI 10.1063/1.4871898), Knott et al. (DOI 10.1021/jp507959q), DeFever and Sarupria (DOI 10.1063/1.4996132), and Li et al. (DOI 10.1073/pnas.2011755117).

## Ring Search

Rings are searched on the already-built water graph; geometry is not used after the graph edge set is fixed. Sorted adjacency tuples are built once. Every bounded DFS state stores one short immutable path, and membership is checked directly against that path. The minimum node must remain the start, and a closing path is accepted only in one direction (`second < last`), eliminating rotational and reverse rediscovery before final canonical ordering.

With the default `ring.definition: chordless`, adding a node checks its graph neighbors already present in the partial path. A connection to any non-previous node is an immediate chord and prunes the branch. A connection back to the start closes the candidate immediately; the path is not extended beyond that closure edge. Random-graph regression compares this optimized traversal with the previous final-only chord test.

With `ring.definition: shortest_path`, every chordless candidate additionally applies the Franzblau shortest-path criterion. For each ring node, a bounded BFS is run only to `floor(size/2)`; the graph distance to every other ring node must equal the shorter distance along the cycle. A frame-local `(source, depth)` cache reuses these bounded distance maps across candidates. This opt-in definition can remove rings and therefore change patch/cage results.

Current behavior:

- supported ring sizes: 4, 5, 6, 7;
- default ring sizes: 4, 5, 6;
- default definition: `chordless`;
- optional definition: `shortest_path`;
- ring nodes are water oxygen indices;
- `ring.size` / `-s` / `--size` controls detection, while YAML `ring.report_size` filters ring tables and GRO files after detection.

The historical `ring.primitive` default was not connected to the search implementation and is no longer emitted. Explicit definition now uses YAML `ring.definition`.

## Half-Cage and Quasi-Cage Terms

`patch` means a connected set of ring faces during search. It is not an output class by itself.

Layer definitions:

```text
L0 = base ring
L1 = side rings sharing every base-ring edge; L1 must close into a full side wall
L2 = rings grown outward from L1
L3 = rings grown outward from L2
```

L2 and L3 may be dangling rings or connected dangling ring chains. They do not need to close. `half_cage.enabled` / `--find-half` and `quasi_cage.enabled` / `--find-quasi` independently control the two reported families. Generic `auto` resolves on in SQQ-Py and off in SQQ-CPP. The default quasi search reports L1; L2/L3 remain available through YAML `quasi_cage.max_layer`, which is inactive when quasi search is off.

`half_cage` is the standard subset of open patches:

```text
hc_5r_5^5
hc_6r_5^6
hc_6r_5^6_6^1
```

Any other valid non-closed layered open patch is reported as `quasi_cage`.

## Half-Cage and Quasi-Cage Algorithm

The search first precomputes:

```text
edge_to_rings: graph edge -> rings using that edge
ring_centers: locally unwrapped O-centroid for each ring
```

`edge_to_rings` is the primary topology filter. `ring_centers` are only used after topology filtering to order and limit candidates.

SQQ retains frame-local caches for symmetric ring-center distances, L2/L3 topology expansions, and patch geometry. These caches are discarded after the frame and therefore never mix topology or coordinates between trajectory frames.

Search order:

1. Choose one allowed ring as `L0`.
2. For every edge of `L0`, use `edge_to_rings` to find rings sharing exactly that base edge.
3. Sort those candidates by ring-center distance to `L0`; keep at most `quasi_cage.max_candidates_per_edge` per base edge unless the limit is disabled.
4. Build one compatibility map between each pair of adjacent L1 candidate lists. DFS accepts only compatible next rings, forward-checks that the following list still has an unused compatible ring, and requires the last side ring to connect back to the first.
5. Reject shifted or overlapped L1 choices with the expected unique-water count check.
6. Classify the L0+L1 patch:
   - if it matches a standard `half_cage`, store it as `half_cage`;
   - otherwise store it as `quasi_cage`.
7. For possible `hc_6r_5^6_6^1`, inspect L2 candidates and classify that larger standard patch as `half_cage`.
8. If `quasi_cage.max_layer >= 2`, grow L2/L3 from the current frontier:
   - find exposed frontier edges;
   - use `edge_to_rings` to get rings sharing those edges;
   - reject rings already in the patch;
   - reject rings touching lower-layer edges, so layer assignment uses the lowest possible layer;
   - sort by ring-center distance and keep at most `quasi_cage.max_layer_candidates`; repeated ring-pair distances are read from the frame-local distance cache.
9. Convert layer candidates according to `quasi_cage.search_policy`:
   - build candidate adjacency through `edge_to_rings`, so candidates are adjacent only when they share a complete graph edge;
   - `bounded` (default) uses small components whole and represents large components by single dangling rings plus deterministic local connected neighborhoods;
   - `exact` enumerates every connected subset up to `max_rings_per_layer` once by fixing the subset minimum ring id; subset, adjacency, and boundary membership use integer masks internally.
10. Cache ordered growth units by sorted patch IDs, sorted frontier IDs, and active limits. Deduplication keys encode patch/frontier membership as integer masks. Bounded mode retains patch-only state deduplication for compatibility. Exact mode deduplicates `(patch, frontier)` so the same patch reached with a different last layer remains a distinct L3 growth state.
11. Classify each new layered patch again as `half_cage` or `quasi_cage`.
12. Check the final ring-set key before constructing geometry. Only a new patch performs PBC unwrapping and center calculation; identical ring sets reuse frame-local geometry.

The algorithm avoids scanning all rings after `edge_to_rings` is built. The default `bounded` policy retains existing candidate caps, layer definitions, deterministic ordering, and `max_layers = 1`. The opt-in `exact` policy may add connected L2/L3 half-layers. Candidate ranking, wall-combination, and layer-state truncation set explicit warnings. Patch maximality and free-patch ownership use ring-to-owner inverted indexes rather than all-pairs subset scans.

Important limits:

- `quasi_cage.max_layer`: default 1 for fast routine analysis; use 2 or 3 to report outer dangling quasi-cage layers.
- `quasi_cage.max_rings_per_layer`: maximum rings in one L2/L3 growth unit.
- `quasi_cage.max_layer_states_per_seed`: per-seed cap for finite growth.
- `quasi_cage.max_candidates_per_edge`: L1 candidate cap per base edge.
- `quasi_cage.max_layer_candidates`: L2/L3 candidate cap per frontier.
- `quasi_cage.search_policy`: `bounded` by default; `exact` preserves frontiers and enumerates connected layer subsets.

## Cage Algorithm

The default cage mode is:

```text
cage.search_mode = grow
cage.seed_mode = ring
cage.max_state_per_seed = 0
cage.max_total_state = 0
cage.max_boundary_candidate = 8
cage.scientific_validation = false
```

Ring seeds remain the default; patch seeds are retained for compatibility and targeted comparisons. `0` state guards mean unlimited exact search. `max_boundary_candidate` does not truncate the exact result. Legacy fast-closure keys are accepted only during configuration migration, ignored, and recorded as adjustments; they are not part of the resolved schema. Mandatory topology validation is unconditional. Optional scientific validation changes only geometric acceptance and the center definition.
### Search Scope and Report Scope

`ring.size` / `--size` defines the shared face-size search universe. Ring and quasi-cage detection support 4/5/6/7. Cage detection intentionally uses only the 4/5/6 intersection of that universe.

For cage search, SQQ generates every trivalent Euler-compatible face composition up to YAML `cage.max_face`:

```text
2*n4 + n5 = 12
n4 + n5 + n6 <= max_faces
```

All generated compositions are searched in one merged grow traversal. Reports and documentation use scientific face-count notation:

```text
5¹²
5¹²6²
5¹²6³
5¹²6⁴
5¹²6⁸       # Type H large cage
4³5⁶6³      # Type H small cage
```

Other accepted compositions use generic labels such as `4^1-5^10-6^2`.

Detection and reporting are separate:

- `all_cages` contains every accepted closed cage in the search scope;
- `cage.report_type: auto` reports every detected cage allowed by `ring.size` / `--size`;
- YAML `cage.report_type` filters the user-facing cage counts, occupancy, GRO, info, and main-summary tables;
- cage report groups expand to exact compositions and duplicate types are removed:

```text
I     -> 5¹², 5¹²6²
II    -> 5¹², 5¹²6⁴
H     -> 5¹², 5¹²6⁸, 4³5⁶6³
HS-I  -> 5¹², 5¹²6², 5¹²6³
TS-I  -> 5¹², 5¹²6², 5¹²6³
I2II  -> 5¹²6³
```

- `cage.report_type` accepts `auto`, `all`, `I`, `II`, `H`, `HS-I`, `TS-I`, and `I2II`; group names may be listed together;
- `cage.report_type: all` reports every detected composition;
- all detected cages, including unreported types, still remove consumed half-cages, quasi-cages, and free rings;
- an explicitly requested cage group is rejected when one of its compositions requires a face size absent from `ring.size` / `--size` or exceeds YAML `cage.max_face`.

The default report scope is `auto`. Therefore, `-s 4,5,6` searches and reports every accepted cage composed of 4-, 5-, and 6-membered faces unless YAML `cage.report_type` narrows the report. For example, `cage.report_type: [I, II]` with `-s 4,5,6` keeps 4/5/6 ring and quasi-cage reporting while cage output is restricted to 5¹², 5¹²6², and 5¹²6⁴.

### Sparse Ring Topology

After ring detection, the pipeline builds one frame-local `RingTopologyIndex`. Its mandatory data are the stable ring-id map, each ring's sorted graph edges, and the sparse reverse index from one graph edge to the rings using it. Cage search consumes only this incidence topology. Ring centers, ring adjacency, cached distances, face-quality metrics, and least-squares normals are constructed lazily when half/quasi search, scientific validation, or hydrate-cluster analysis actually requires them. No topology or coordinate cache crosses a frame boundary.

The Python and C++ engines implement the same scientific contract with their native containers. Python uses sparse dictionaries/sets and C++ uses compact CSR-style incidence arrays plus local vectors. They do not share source code, but they use the same ordering, state, feasibility, closure, and validation rules.

### Exact Sparse GROW Logic

1. Generate every Euler-compatible 4/5/6 target composition in the configured scope and precompute target face-count and total-incidence constraints.
2. Start from each canonical seed. A single-ring seed cannot later add a lower-ranked ring, which prevents rediscovering one shell from every face. Patch seeds use an equivalent earlier-seed subset rule.
3. Initialize a branch with a sorted face list, face-membership set, local `edge_count` mapping, and the set of edges currently used once. Edges used twice are closed; any third use is rejected.
4. Encode compatible target compositions as a compact mask. Face-count excess, insufficient remaining face incidence, or incompatible parity removes an impossible target before expansion.
5. Record the exact sorted face tuple in a per-seed visited set. The set is released as soon as that seed completes rather than accumulating for the full frame.
6. If no open edge remains, require an exact target composition and submit the shell to the mandatory topology validator.
7. Otherwise inspect the open edges and choose one having the fewest currently addable rings. This minimum-remaining-value order changes traversal cost only.
8. Visit every eligible neighboring ring in stable rank order. `cage.max_boundary_candidate` is not a branch cap and never drops a candidate.
9. Add the ring by updating only its local edge counts, open frontier, face counts, and target mask; recurse; then undo those changes in place.
10. Continue until closure or target infeasibility. `cage.max_state_per_seed` and `cage.max_total_state` default to `0` (unlimited). A positive guard raises an error and rejects the complete frame; no partial cage result is accepted or published.
11. Deduplicate accepted objects by their complete face set and scientific identity. Final deterministic ordering by cage type, water membership, and face topology assigns equal Py/CPP cage sets equal frame-local cage IDs.

The old implementation attached a frame-wide mask to every active ring/edge and copied large mask states during growth. On large crystalline fixtures, memory therefore scaled with global topology multiplied by explored state. The sparse implementation stores global incidence once and makes branch memory proportional to the local shell boundary. It does not round coordinates, alter graph construction, restrict target types, or approximate the search.

Default acceptance criteria:

- every edge is used exactly twice;
- Euler characteristic satisfies `V - E + F = 2`;
- the face-adjacency graph is edge-connected;
- incident faces around every shell vertex form one cyclic vertex link;
- every shell vertex is trivalent;
- face counts match one generated target composition;
- the same scientific cage identity was not already accepted.

These topology checks are always applied before cage type/isomer assignment in SQQ-Py and SQQ-CPP. They reject disconnected, pinched, branched, and non-manifold shells independently of `cage.scientific_validation`.

### Optional Scientific Geometry Validation

`cage.scientific_validation = false` is the default and is independent of the analysis engine. `false` disables only the additional geometry checks; it never bypasses the mandatory topology checks above. Setting it to `true` additionally requires:

- each ordered ring face is locally unwrapped across PBC and fitted by SVD; its planarity RMS must not exceed `cage.max_face_planarity_rms_nm`;
- its cyclic O-O edge-length coefficient of variation must not exceed `cage.max_face_edge_cv`, and its projected area must be nonzero;
- the consistently outward-triangulated shell must have volume at least `cage.min_cage_volume_nm3`.

An accepted scientific-validation cage uses the tetrahedral volume centroid of the oriented triangle shell. The default path continues to use the mean of locally unwrapped cage-water coordinates. Consequently, enabling scientific validation may remove geometrically distorted cages and may change guest occupancy or geometry-resolved hydrate-cluster edges. The now-mandatory topology checks can reduce cage, isomer, occupancy, and hydrate-cluster results relative to builds that accepted non-manifold shells. Raw ring and half/quasi searches, order parameters, and ice classification are unchanged; ownership-filtered free-ring and free-patch outputs can increase when rejected cages no longer consume them.

The built-in scientific thresholds are `0.06 nm` planarity RMS, `0.35` edge-length CV, and `1.0e-6 nm^3` minimum volume. They are explicit configuration values rather than hidden constants.

## Hydrate Cluster

Hydrate_cluster is optional. Its built-in value is off, and the overall default remains off because the default engine value is `py`:

```text
hydrate_cluster.enabled = false
hydrate_cluster.min_cage = 2
```

Engine values `00` and `py` with resolved cluster search can run cluster analysis; values `99` and `cpp` reject it. The retained CLI control is `--find-cluster on/off`; YAML `hydrate_cluster.min_cage` owns the component threshold. The explicit find-cluster value has precedence over YAML and the engine preset. Cluster search populates every selected `info` and main-summary output but does not add an unselected output type. No preset includes `cluster-gro`; it must be selected explicitly. Output type `cluster-detail` controls the optional domain and one-row-per-cluster CSV files. Explicit `cluster-detail` or `cluster-gro` requires resolved cluster search on.

Hydrate_cluster uses `result.all_cages`, the complete detected cage set in the selected ring/search scope. YAML `cage.report_type` filters cage counts, occupancy, GRO, Markdown cage tables, and main-summary cage columns only; it does not filter the cluster graph or phase evidence. Cluster hierarchy/detail/domain records resolve cage IDs against the same complete set, so an unreported cage can remain topologically necessary without appearing in the report-scoped cage table.

The high-level hierarchy classifies hydrate type and polycrystalline boundaries on a cage-connection graph using the explicit shared-face fingerprints and deterministic domain rules below; related scientific context is described in [DOI 10.1088/1361-648X/ad52df](https://doi.org/10.1088/1361-648X/ad52df).

### Physical shared-face cage graph

1. Use `result.all_cages` (falling back to `result.cages` only for legacy result objects).
2. Build `ring_id -> cage_ids` from each cage face list.
3. Treat one complete shared ring as a potential cage-cage edge.
4. A physical ring face can separate at most two cages. When ring geometry is available, locally unwrap the face, fit its plane, and select the best cage center on each side. When geometry is unavailable, accept only a face referenced by exactly two cages.
5. Find deterministic connected components in the resulting undirected graph.
6. Report components with cage count >= `hydrate_cluster.min_cage`; count cages in smaller components as isolated cages.

### Local phase fingerprints and spatial consensus

For every graph node, SQQ counts first-shell labels of the form `(neighbor cage type, shared face size)`. Strict evidence rejects unexpected label types and allows each expected count to differ by at most one.

The sI templates are:

- `5^12`: twelve `5^12 6^2` neighbors through 5-ring faces;
- `5^12 6^2`: four `5^12` neighbors through 5-ring faces, eight `5^12 6^2` neighbors through 5-ring faces, and two `5^12 6^2` neighbors through 6-ring faces.

The sII templates are:

- `5^12`: six `5^12` and six `5^12 6^4` neighbors through 5-ring faces;
- `5^12 6^4`: twelve `5^12` neighbors through 5-ring faces and four `5^12 6^4` neighbors through 6-ring faces.

The sH templates are:

- `5^12`: four `5^12`, four `4^3 5^6 6^3`, and four `5^12 6^8` neighbors through 5-ring faces;
- `4^3 5^6 6^3`: three `4^3 5^6 6^3` neighbors through 4-ring faces, six `5^12` neighbors through 5-ring faces, and three `5^12 6^8` neighbors through 6-ring faces;
- `5^12 6^8`: twelve `5^12` neighbors through 5-ring faces, six `4^3 5^6 6^3` neighbors through equatorial 6-ring faces, and two `5^12 6^8` neighbors through axial 6-ring faces.

These counts are shared-face incidences. They need not be distinct cage ids in a minimal periodic cell. Their balance is consistent with the ideal sH cell ratio of three `5^12`, two `4^3 5^6 6^3`, and one `5^12 6^8`.

The conservative sH composite remains supplemental high-confidence evidence: two nonadjacent `5^12 6^8` anchors, exactly six common `5^12` cages connected to both anchors through 5-ring faces, exactly six `4^3 5^6 6^3` cages, and at least one adjacent medium-cage bridge between the anchors.

A strict fingerprint is no longer the only way to initialize a domain. SQQ also scores distributed spatial evidence in the current frame:

1. `matched` is the sum of each observed expected label capped at its template count.
2. `coverage = matched / expected labels`; `purity = matched / all observed labels`.
3. `support` is the harmonic mean of coverage and purity.
4. A spatial candidate requires coverage >= 0.50, purity >= 0.50, and support >= 0.55.
5. Candidates are connected only by face labels allowed by both endpoint templates. Iterative removal of nodes with degree below two leaves the graph 2-core.
6. A retained component requires at least three cages, mean support >= 0.60, and a phase-defining hexagonal edge: `5^12 6^2`--`5^12 6^2` for sI, `5^12 6^4`--`5^12 6^4` for sII, or `4^3 5^6 6^3`--`5^12 6^8` for sH.
7. Spatial cores are anchored only by phase-specific cages: `5^12 6^2` for sI, `5^12 6^4` for sII, and `4^3 5^6 6^3`/`5^12 6^8` for sH. Shared `5^12` cages provide spatial support without becoming mandatory anchors for competing phases. The anchors validate phase identity and later domain retention; every cage that survives the complete spatial-core checks is nevertheless included in that seed's members and internal shared-face evidence.

Strict and spatial evidence are internal. `seed_count` counts the contained evidence objects, and `seed_cage_count` counts their unique domain anchors or strict neighborhoods. Neither value is used as a public phase category.

### Expansion and exclusive domains

sI, sII, and sH expand independently from every strict-seed member and every validated spatial-core member. Spatial-core anchors remain a separate subset used to require phase-specific evidence when an exclusive domain is finalized. A growth candidate must:

- use a cage type supported by the phase template;
- have at least one compatible internal fingerprint label;
- not exceed any expected fingerprint count by more than one;
- connect through a face label allowed by both endpoint templates; and
- have a structurally phase-compatible shared-face neighbor fraction strictly greater than `hydrate_cluster.phase_ratio` (default `0.5`) across all adjacent cages, and connect to the accepted phase region.

`--phase-ratio` overrides the YAML threshold. `hydrate_cluster.assignment_rule: legacy` retains the previous two-accepted-contact expansion and overlap handling; an explicit CLI ratio selects `majority`. Strict and spatial seed anchors are not subject to expansion filtering. A cage anchored in one phase retains that phase despite competing growth claims; a cage anchored in multiple phases remains ambiguous between those phases. Only non-anchor overlaps use the largest compatible-neighbor fraction, with equal fractions remaining ambiguous. Compatibility is structural (endpoint cage types and shared-face label), not the neighbor's already-assigned phase. Every neighbor is counted once, including incompatible neighbors in the denominator. Fractions for competing phases have a common denominator and are compared using integer support counts.

For sH, the same edge check includes pentagonal `5^12` contacts, square medium-medium contacts, equatorial medium-large hexagonal contacts, and axial large-large hexagonal contacts. Strict/composite-seed internal edges remain trusted evidence; spatial-core edges must pass the ordinary template check.

After all phases collect claims independently, SQQ forms domains from cages claimed by exactly one phase. Domain edges must remain phase-compatible, and every connected domain component must contain at least one complete strict or spatial seed anchor set. Overlapping anchors remain ambiguous and cannot authenticate an exclusive domain; a component with no complete unambiguous anchor set is not promoted to a domain. Keeping anchors distinct from members prevents shared support cages from authenticating a phase by themselves, while seeding from all validated members avoids dropping a legitimate core cage before expansion. Same-phase regions separated by non-domain cages remain separate domains. Domain ids are deterministic within a frame and are not tracked across frames.

All spatial scoring is frame-local. No previous/next frame, persistent cage id, hysteresis, or temporal smoothing is used. Therefore one frame analyzed alone has the same phase assignment as that frame analyzed in a trajectory or compatible multi-file group. True topology changes can still cross the fixed spatial thresholds.

### Boundaries and cluster type

After exclusive domains exist, SQQ partitions every reported cluster into mutually exclusive cage categories:

1. `classified_cage_ids` is the union of all final sI, sII, and sH domain members.
2. For each non-domain cage, inspect its complete shared-face neighbors in the same connected component.
3. In `majority` mode, competing phase claims first place the non-domain cage in `ambiguous_cage_ids`, even when it touches a domain. Otherwise, if at least one neighbor is a final domain member, place only the non-domain cage in `boundary_cage_ids`.
4. Do not mark the contacted domain cage. A direct shared-face edge between two different phase domains leaves both endpoints classified in their original phases and creates no boundary cage by itself.
5. Stop after the first external non-phase layer. Boundary membership is not propagated through another non-domain cage.
6. In `legacy` mode, boundary contacts retain their original precedence over competing claims. A remaining non-domain cage with competing phase claims enters `ambiguous_cage_ids`; every other residual cage enters `unclassified_cage_ids`.

These four sets are pairwise disjoint and cover the complete cluster:

```text
classified | boundary | ambiguous | unclassified = all cluster cages
classified & boundary = empty
boundary & ambiguous = empty
boundary & unclassified = empty
```

Boundary is a generic topological category. SQQ does not create `sI-boundary`, `sII-boundary`, `sH-boundary`, phase-boundary context, or transition-cage categories. A non-domain cage touching more than one phase domain is still one boundary cage.

`HydrateDomain.boundary_cage_ids` stores the external non-domain boundary cages that directly contact that domain. Public domain-detail fields expose this relationship as `external_boundary_contact_count` and `external_boundary_contact_ids`; these are adjacency records, not additional cage classifications. Cluster detail records expose the four category ID sets and `boundary_composition`.

Neighboring cages can share vertices and complete face waters, so separate structure views may contain common water coordinates even though cage IDs are disjoint. Scientific ownership and regression checks therefore use cage IDs or the detected cage/ring edge graph rather than coordinate unions.

The mixed sI/sII real-GRO regression contains one 334-cage main cluster partitioned into 260 classified cages (66 sI and 194 sII), 69 boundary cages, 0 ambiguous cages, and 5 residual unclassified cages. Five additional cages occur in isolated or below-threshold components. All four main-cluster cage-ID sets are disjoint.

### Compact per-frame cluster hierarchy

Cluster reporting reuses the finalized `HydrateCluster` and `HydrateDomain` objects; it never reruns search, expands a domain, or changes cage ownership. When resolved cluster search is on and `info` is selected, `Frame Information` records `find_cluster: on` and the report adds one compact `Hydrate Cluster` table. Search off omits the section. Cluster search does not force `info` or a main-summary type, so an output selection without `info` creates no Markdown report.

Each `cluster_XXXXX` row reports the number of unique cage IDs in that connected component. Its children are deterministic sI/sII/sH domain rows, boundary, and compact unclassified topology, each subdivided by detected cage type. For this compact display only, `unclassified` is the deduplicated unresolved set: stored `ambiguous_cage_ids` and `unclassified_cage_ids` plus any uncategorized residual cluster cages. The main summary and cluster-detail CSV preserve those fields separately. Zero-count rows are omitted, multiple clusters are written sequentially, and `isolated` is one final top-level count with no cage-type children. Parent-child totals are conserved. Tree symbols decorate both `item` and `cage_qty`; Markdown columns are padded by display width.

```text
## Hydrate Cluster

| item               | type         | cage_qty |
| ------------------ | ------------ | -------- |
| cluster_00001      | mixed        | 334      |
| ├ domain_00001     | sI           | ├ 66     |
|   ├ 5¹²            |              |   ├ 13   |
|   └ 5¹²6²          |              |   └ 53   |
| ├ domain_00002     | sII          | ├ 194    |
|   ├ 5¹²            |              |   ├ 131  |
|   └ 5¹²6⁴          |              |   └ 63   |
| ├ boundary         | boundary     | ├ 69     |
|   ├ 5¹²            |              |   ├ 24   |
|   └ 5¹²6³          |              |   └ 45   |
| └ unclassified     | unclassified | └ 5      |
|   ├ 5¹²6³          |              |   ├ 2    |
|   └ 4¹5¹⁰6²        |              |   └ 3    |
| isolated           | isolated     | 5        |
```

The table contains no cage IDs, seed lists, confidence values, water membership, or guest records. Those remain in the existing plotting/detail outputs. The formatter changes presentation only and cannot change ring, cage, phase-domain, boundary, occupancy, order-parameter, or ice results.

### Native cluster GRO views

`cluster-gro` is a separate search-dependent output. Engine values `00` and `py` write it only when cluster search resolves on and YAML `output.type` selects it. Search off writes no cluster GRO output. The ordinary `gro` umbrella remains limited to ring, half-cage, quasi-cage, cage, and ice files. A later invocation aimed at an existing nonempty result uses a new numbered sibling and therefore never has to remove stale files from the earlier run.

For each frame, output aggregates cage IDs across every reported cluster and every domain of the same category:

- sI is the union of all sI domain cage IDs;
- sII is the union of all sII domain cage IDs;
- sH is the union of all sH domain cage IDs;
- boundary is the union of all generic boundary cage IDs.

Ambiguous, residual unclassified, and isolated/below-threshold cage IDs are intentionally omitted. Each category maps its cages back to water membership, deduplicates waters, and writes complete water molecules in original frame order. Guests, CNT atoms, and other non-water molecules are never added. An absent category has no file unless `output.write_empty_file` is true.

Grouped layout writes:

```text
<frame>/hydrate_cluster/<frame>_cluster_sI.gro
<frame>/hydrate_cluster/<frame>_cluster_sII.gro
<frame>/hydrate_cluster/<frame>_cluster_sH.gro
<frame>/hydrate_cluster/<frame>_cluster_boundary.gro
```

Flat layout writes the same four canonical filenames directly under `<frame>/`.

Cluster GRO export is coordinate-preserving, not a visualization reimaging step. Every selected atom retains the exact wrapped coordinate from the analyzed frame and every category file copies the original box unchanged. Categories are never independently translated, centered, unwrapped, or made whole. Periodic and percolating networks can therefore retain apparent bonds across box faces: one single-copy GRO cannot remove every periodic seam without changing the original coordinate representation.

Scientific exclusivity applies to cage IDs. Neighboring cages from different categories share face waters physically, so their category GRO files may contain some of the same complete water molecules even though no cage ID belongs to more than one category.

A cluster is `sI`, `sII`, or `sH` when its domains contain one unique phase, `mixed` when multiple domain types occur, and `unclassified` when no domain exists. No phase or boundary label is inferred from cage composition alone.

Public motif output is not generated in the current development version. The compatibility motif return slot remains empty, and neither a `Hydrate Motif` Markdown section nor a `hydrate_motif` main-summary table is written.

## Cross-Frame Cage Tracking

Tracking is one shared temporal identity layer over the accepted closed cages produced by SQQ-Py or SQQ-CPP in each selected frame. It does not change the water graph, ring set, cage search, cage type, occupancy, or hydrate phase/domain assignment. Each frame is reduced to a compact snapshot containing frame/time/source, orthorhombic box, frame-local cage ID, canonical cage type, sorted face-size topology, stable member-water identities, wrapped cage center, phase labels, and non-exclusive guest IDs. A water identity is its one-based topology atom position, not the width-limited serial stored in a GRO atom record.

### Persistent identity

Candidate generation is sparse by water identity: an inverted current-frame water-to-cage map counts shared waters only for pairs that actually overlap. A pair must satisfy all configured minimums for shared-water count, Jaccard similarity, and shared fraction relative to the smaller cage. `max_center_distance_nm`, when non-null, is an additional orthorhombic minimum-image guard. Face-size multiset similarity, center proximity, and optional guest similarity rank surviving candidates; guest continuity contributes only a small tie-break term and cannot create a candidate without sufficient water overlap.

One deterministic maximum-weight bipartite assignment selects the global one-to-one continuation set rather than accepting cage pairs greedily. Disconnected components of the sparse candidate graph are solved independently because no admissible edge crosses them; each local matrix retains the same global match bonus, blocked cost, dummy columns, row order, and column order. A 1x1 component still compares its candidate cost with the dummy cost instead of being accepted unconditionally. The result is mathematically identical to the dense formulation for every valid configuration while avoiding a frame-wide dense matrix. Stable snapshot sorting and assignment tie handling give newly born cages persistent IDs `t1`, `t2`, ... in deterministic order. A compatible cage retains its ID through cage-type or phase-label changes. Candidate evidence compares the current cage with the most recently observed shell of each active or dormant track, not permanently with its first shell. Progressive water exchange can therefore retain one ID only while every accepted adjacent or gap-bounding shell pair continues to satisfy the unchanged thresholds; overlap with the initial shell is not an additional requirement. Frame-local cage IDs remain stored in observation metadata for auditability.

Every accepted continuation also stores diagnostic evidence without changing the candidate gates, score, assignment, or persistent ID. The diagnostic set comprises the number of qualifying candidates sharing either endpoint (`match_candidate_count`, which includes the accepted pair itself, so an unopposed continuation reports `1`), assigned and runner-up scores, their margin, configured-threshold margins, near-threshold status, and gap evidence. `track.ambiguity_score_margin` and `track.near_threshold_tolerance` classify a match as `secure`, `ambiguous`, or `gap_bridge`; classification has no break policy and therefore cannot alter `tID` assignment. `match_diagnostic_source` records how the classification was obtained: `computed` for live tracking, `migrated_partial` when it was derived from archived evidence and archived thresholds of an older state, and empty for births and for legacy observations whose threshold-dependent diagnosis is not recoverable; `statistics/tracking_quality.csv` repeats it as `diagnostic_source`. Numeric `track.*` thresholds must be numbers: YAML `true`/`false` is rejected instead of being silently read as `1.0`/`0.0`.

`track.gap_frame` counts consecutive selected frames in which a cage may be absent. The default `0` expires an unmatched cage immediately. A positive value keeps a dormant state for at most that many selected frames; any later match records the exact gap on the observation and emits a `gap` event. Optional `track.max_gap_ps` additionally rejects a proposed bridge when the elapsed physical time between its bounding observations exceeds the limit. It is `null` by default and requires physical time on every selected frame when enabled. Selected-frame spacing may be irregular or contain equal times but must not decrease. Frame gaps use selected-frame counts, whereas `max_gap_ps`, `gap_time_ps`, duration bounds, and sampled-state integrals use the actual effective times without replacing them by a nominal interval. Snapshot indexes must remain consecutive, so an analyzed frame with no cages is represented explicitly as an empty snapshot and cannot disappear from the time axis.

### Events, lifetime, and guest residence

Raw Track events are `birth`, `death`, `type_change`, `phase_change`, `gap`, guest/occupancy changes, and split/merge candidates. Resolved type and phase changes require directly consecutive cage observations. When the same persistent shell is recovered after one or more permitted missing-cage frames, changed labels are instead stored as `type_change_unresolved` or `phase_change_unresolved`, with the gap length/time and censoring evidence; no event time is invented inside the gap.

A split or merge is first recorded as `split_candidate` or `merge_candidate` with water-conservation, PBC-aware center-displacement, and topology evidence. Overlap produced by neighboring cages that retain their own persistent IDs is marked `candidate_stable_neighbors`, while branches lacking the configured number of source/target waters unique to that branch are marked `candidate_shared_water_only`; neither status is confirmable. A supported candidate becomes `split_confirmed` or `merge_confirmed` only after every assigned destination shell again satisfies the unchanged water-overlap, topology, and optional center-distance criteria in the next selected frame. Confirmation therefore requires independent branch-water contribution and one-additional-frame persistence. It remains conservative lineage evidence rather than a mechanistic reaction assignment, and primary Hungarian matching is unchanged.

Births in the first selected frame and tracks still active in the last selected frame are left/right censored. Physical disappearance occurs somewhere after the last observed sample and no later than the first absent sample, so it is interval-bounded rather than assigned an exact time. `observed_span_ps` is last-observed minus first-observed time. `lifetime_lower_ps` is that observed span. `lifetime_upper_ps` is the interval from the selected frame preceding first observation to the selected frame following last observation when both bounds exist; otherwise it is null. `occupancy_time_ps` is a sampled-state integral: interior samples use half the preceding plus half the following time interval, while an endpoint sample uses its one adjacent interval. A one-frame input has zero measurable sampled duration. `gap_time_ps` sums elapsed observation-to-observation spans across accepted explicit bridges. The compatibility `lifetime_ps` retains its former first-observation-to-first-absence convention.

`lifetime_distribution.csv` remains a descriptive distribution of compatibility duration samples and is not labeled censor-aware. `statistics/lifetime_survival.csv` reports two discrete-time Kaplan-Meier tables on the selected-frame grid, distinguished by the `time_basis` column. `first_absence` places a completed lifetime at its first absent selected frame (the interval upper endpoint and compatibility `lifetime_ps` convention); `last_observed` places it at its last observed frame (the interval lower endpoint). These are bracketing sensitivity estimates, not a claim that the unobserved continuous death time is exact. Right-censored tracks enter at their observed lower duration; left-censored tracks and samples without physical time are excluded and counted in `left_censored_excluded` and `time_unavailable_excluded`. Each row carries `number_at_risk`, `deaths`, `right_censored`, `survival_probability`, Greenwood variance and standard error, and bounded 95% normal-approximation `confidence_lower`/`confidence_upper`. Event IDs `e1`, `e2`, ... are assigned in chronological frame order after tracking completes, so `cage_event.csv` is stable regardless of the order in which events were detected. A track that is still within its `gap_frame` allowance when the last selected frame ends is `right_censored` without a `death` event, because its disappearance was never observed.

Guest identity sets are compared only between directly consecutive observations of one water-shell track. SQQ emits `guest_enter`, `guest_exit`, or `guest_exchange`, plus empty/single/multiple occupancy-class changes and the exact before/after identity composition. A changed guest set across an accepted cage gap becomes `unresolved_across_gap`, because its event time cannot be assigned. Guest residence lifetime and exact occupancy-state residence use the same observed-span, interval-bound, sampled-time, and censoring conventions as cage lifetime. A recognition gap splits the visible residence into separate segments; the adjacent segment boundaries are reported as `left_gap_unresolved`/`right_gap_unresolved`, their finite visible spans remain lower bounds, and `residence_lifetime_upper_ps` is null rather than treating a missing cage as proof of guest absence. One guest can contribute residence lifetimes to several cages because the underlying polyhedron occupancy is non-exclusive; guest changes never create a cage `tID`.

### Analyze integration

Analyze has a dedicated tracking sink independent of optional rendering. A worker reduces each successful `FrameResult` to a compact snapshot before publishing its frame files and transfers the snapshot instead of the complete result; after the ordered sink consumes it, the executor clears both the full result and snapshot from its retained outcome. Snapshot-validation errors are carried separately from the scientific task status: Analyze preserves valid per-frame output and disables only that topology group's persistent state, whereas raw Track treats the same error as fatal. For every complete selected-frame sequence, Analyze writes `track_state.json`, six compatibility CSV tables, additive statistics, a cage-type transition network, and the Markdown summary `track_info.md` under `track/`, whether or not `sqq-render` is selected. When rendering is enabled, the completed persistent-ID result is passed to `RenderSession`, which atomically rewrites cage-center (`C`) and cage-membership (`M`) TSV records before publication. A failed frame never gets silently compressed out of a continuous trajectory: that topology group's persistent state is skipped with a diagnostic while already valid per-frame scientific outputs remain available.

The versioned JSON state contains frame stamps, configuration, tracks/observations, events, and optional render-source provenance. Schema version 4 is written. Schema 2/3 observations can recover threshold margins and partial status diagnostics only from their archived evidence and archived thresholds. Schema 1 did not archive effective thresholds, so its raw evidence remains readable but threshold-dependent diagnostics stay `unavailable`; current defaults are never substituted retroactively. Migration also converts an archived type/phase change whose destination observation bridges a gap into the corresponding unresolved event. A future matching configuration cannot be retroactively applied in `--source` mode because the assignments have already been made; Track reports the stored settings. Slotted public Track dataclasses use name-based Python pickle state and accept both the dictionary representation written before 0.5.7 and the positional representation used by early 0.5.7 development builds. Generic callers should use `dataclasses.fields` or `dataclasses.asdict`; instance dictionaries and weak-reference support are not part of this compact record contract.

### Track workflow and targets

Raw Track run metadata uses the actual execution policy after worker/task caps and backend resolution (`run.workers_resolved`, `run.parallel_backend`, `run.math_threads_per_worker` in resolved YAML), including failures after execution starts. Requested settings remain separate in the parallel configuration. Imported-source Track records one serial worker because it does not analyze trajectory frames.

`sqq track` has two mutually exclusive data paths:

- raw `-i` input reuses Analyze readers, frame selection, engine dispatch, and `-dt`, then tracks the resulting stream;
- `--source` imports an existing Analyze `track/track_state.json` without rerunning frame science. A complete `sqq_render/` bundle is imported and validated when present; genuinely absent coordinates permit cage-info/statistics-only output with a warning. An incomplete package, failed provenance validation, or Track-result source is still rejected.

Source mode reads the Analyze engine from `sqq_config_resolved.yaml`, preserves the original `sqq-py` or `sqq-cpp` identity, and applies C++ half/quasi capability normalization. An explicit `-e` cannot change the imported engine family; same-family presets retain the stored identity with a warning. Sources remain read-only. A present render package must be exactly the four files named by the Tcl manifest and must pass state/provenance validation. Track results remain terminal, including the new root-level all-target layout and coordinate-free results; `run.command` records the producing command. Raw-input Track state stores an empty `source_provenance` record.

```bash
sqq track --source ./result_sqq --target all -o ./result_track
```

With neither option, exactly one state is discovered from the current directory. Raw Track accepts one trajectory or one stacked GRO because its target is one physical time series. Before frame analysis, it resolves the exact effective time used at runtime for every selected frame: stored reader time takes precedence, while a missing time uses `input.first_file_time_ps + raw_frame_index * input.frame_time_step_ps`. The complete effective sequence must be finite and nondecreasing. Raw Track can analyze frames in parallel with `-w`, while a single ordered accumulator links their snapshots. Auto workers are capped at two because each worker opens its own trajectory reader; explicit `-w` is honored. Track has a fixed configuration/state/CSV/target-render output set; `--output-type` does not alter it. A source containing several topology groups must be narrowed to one `result_A`/`result_B` directory. Source Track cannot reclassify phases, so `--phase-ratio` requires raw `-i` input.

`--target` accepts `all`, canonical or compact cage types, `sI`/`sII`/`sH`/boundary categories, and persistent IDs. Phase targets require SQQ-Py and automatically enable cluster search only for raw input; imported state cannot gain missing phase labels retroactively. Mixed targets are de-duplicated. `all` uses the result root's `gro/` and `sqq_render/`, with one run-level statistics set under `track/`; there is no `track/all/` copy. Other targets retain `track/type_<type>/`, `track/phase_<phase>/`, or `track/cage_<tID>/`, each with the same frame/render layout. Type and phase targets include complete selected lifecycles. Persistent-ID targets must exist. Generated renderers pass their initial target-ID list to one view update.

The run-level `track/` directory contains state, `track_info.md`, `cage_track.csv`, `cage_event.csv`, `cage_population.csv`, `guest_residence.csv`, and `lifetime_distribution.csv`. `statistics/` adds tracking quality, lifetime survival, lineage, guest events/residence, and occupancy-state statistics. `network/` contains directed node/edge CSVs and an optional PNG; rates use directly observed source-state exposure. Filtered targets reuse per-track rows and rebuild only selection-dependent aggregates. All-target reports are not copied into a second directory. The merged `cage_observation.csv` is replaced by the shared per-frame cage-info writer described below. Target membership TSVs use bounded batches of at most 128 destinations; GRO/XTC are hard-linked when permitted and copied otherwise. Treat coordinate files as immutable: unlinking or replacing one path is safe, while an in-place edit may change sibling targets. Empty selections still produce header-only frame lists and empty statistics; rendering is selection-free when coordinates are available, and the final page reports the empty target.

A raw-input persistent-ID target with pre-birth frames needs the history of its birth water set before the cage existed. While the single analysis pass runs, each frame is reduced to one compact precursor record (water-oxygen identities, residues, coordinates, the render atom mapping for the configured atom scope, water-water edges, and the water sets of rings, half-cages, quasi-cages, and cages) and spooled as JSON into the run-private workspace only until every requested persistent ID has first appeared. Later frames do not extend the spool. After tracking, records from frame 0 through the latest required birth frame are read and classified one at a time, so the complete prefix is never retained in memory. They classify each birth water set backwards through dispersed, connected, ring, half/quasi, and cage states, write `precursor_state.csv` and `water_history.csv`, and add precursor membership to that target's VMD package. If a record is missing, the prefix is re-analyzed through the shared runner (`Precursor Pass`) and classified as each frame completes, so both paths produce identical files without retaining the fallback record sequence. A target already present in the first selected frame has no precursor interval. Imported state lacks full pre-cage graph/ring/patch objects and writes an explicit unavailable record instead.

The shared Tcl renderer recognizes persistent IDs in both Analyze and Track packages. `sqq target save` atomically writes the current selected ID or comma-separated IDs to `sqq_target.txt` beside the render files for reuse in a later `--target` command.

### Streaming and validation

CLI Analyze and raw Track retain frame stamps plus only active/dormant cage matching state and lightweight per-track handles. Every accepted observation and emitted event is appended to a run-private SQLite spool in deterministic insertion order; final results expose repeatable read-only ordered views over that store, and target filtering stays lazy instead of copying observation/event sequences. The spool uses exact serialized Python values, is not a published result or resume checkpoint, and is deleted only after all state, reports, target packages, and the final summary have consumed it. `track_snapshots()` and `track_cages()` keep their established in-memory tuple behavior for the public programmatic API.

The bounded-memory path was exercised on a 1.417 GB, 1,001-frame LAMMPS trajectory. Analyze completed in 905.678 s with a 1.605 GB peak aggregate working set; source Track completed in 12.943 s with a 169.964 MB peak. A raw SQQ-Py Track run selecting 63 frames completed in 663.684 s with a 244.113 MB peak, stayed near 195-202 MB during analysis, and left no private Track workspace after successful publication. These measurements characterize resource use; they do not alter sampling, precision, or any scientific acceptance rule.

The ordered runtime sink consumes each compact snapshot before the executor stores a lightweight outcome with both `result` and `snapshot` cleared, so bookkeeping does not recreate the trajectory history. Per-observation records are slotted dataclasses. JSON state is streamed frame by frame, track by track, and event by event; tracking quality uses the ordered observation view directly. Cage-info materializes only current-frame rows and sparse neighbor mappings. SQLite ordering preserves deterministic frame/track/cage and event order. The observation API remains available without the former merged observation CSV.

Outside opt-in scientific geometry validation, both engine adapters compute the published cage center through the same engine-independent, deterministically ordered PBC-connected centroid helper. Native cage recognition and occupancy remain native; this shared final reduction removes approximately machine-epsilon summation-order differences that could otherwise perturb an exactly tied Track assignment. It changes no distance cutoff, accepted cage, coordinate precision, or matching tolerance.

A new Analyze render source stores SHA-256 identities for its four files together with atom count, fixed-topology atom identity, component signature, selected-frame/time mapping, persistent cage mapping, and Track-configuration identity; the digests, atom count, and topology identity are produced by the package writer itself. Source Track validates the Tcl manifest, nonempty files, GRO/XTC atom agreement, XTC/membership/state frame agreement, topology-stable guest atom membership, frame times, cage identities, and saved provenance before any target package is published. A discovered package reads its frame count from the `frames=N` GRO title (falling back to a membership scan for packages without it) and is otherwise re-read in full: the topology GRO and the membership TSV are hashed while they are parsed, so each is read once, and the XTC is read for its shape and its hash. Legacy states without provenance receive the same structural and semantic validation but cannot provide cryptographic source binding.

Validation covers stable and ambiguous matches, progressive water exchange at and below the acceptance boundary, irregular physical-time spacing, physical/frame gaps, PBC translation and PBC-crossing lineage, resolved and gap-unresolved type/phase changes, shared-neighbor exclusion, candidate/confirmed lineage, guest entry/exit/exchange, gap-censored occupancy residence, interval/censoring fields, directed reciprocal transitions, deterministic IDs, and v1/v2/v3/v4 state migration. Both Track paths finish through the shared final `Tracking Results` page described above.

## Guest Occupancy

Cage centers are computed from the locally unwrapped O coordinates of the cage waters. Hydrogens are not used in the cage center.

For each accepted cage, SQQ checks all selected guest molecules. `guest.center_mode` is active:

- `center_atom` (default) and `auto` use the configured center atom when present. The built-in `guest.center_atom` maps `CH4`, `CO2`, and `MET` to atom name `C`, so these residues use their carbon atom; a guest without a matching configured center falls back to a PBC-aware residue centroid;
- `centroid` always unwraps all guest atoms around one molecular anchor before calculating the centroid.

The same centroid helper is shared by occupancy and MCG and guest centers are precomputed once per frame. This fixes cross-boundary multi-atom guests whose raw arithmetic mean lies near the box center; occupancy values can intentionally differ from earlier releases for those molecules. A reusable orthorhombic-PBC cell index first selects only guest centers within the cage candidate radius, then performs the established exact minimum-image distance check. Guest iteration order and non-exclusive assignment to overlapping cages are unchanged.

Public guest membership uses one topology-stable identifier derived from the guest's minimum normalized atom index and formatted as `g########`. It does not combine `resname` with width-limited or reused residue IDs, so two distinct molecules cannot collide merely because GRO residue numbering wrapped. Python occupancy, the native adapter, render membership, and Track guest residence all use this shared identifier.

Default `cage.occupancy_mode = polyhedron` triangulates the cage ring faces and uses a point-in-polyhedron solid-angle test. Candidate points are evaluated in float64 batches while triangle contributions are accumulated in the original face order; values numerically near the `2*pi` membership boundary fall back to the scalar implementation. Degenerate point-on-vertex triangles contribute zero solid angle rather than forcing an inside result. `center` uses only a center-distance cutoff, and `auto` accepts either method.

## Ownership Rule

Output ownership follows:

```text
cage > quasi_cage > half_cage > ring
```

Rules:

- patches consumed by any detected cage are not written as free `half_cage` or `quasi_cage`, even when that cage type is not reported;
- a `half_cage` whose ring set is a true subset of a `quasi_cage` is consumed by that `quasi_cage`;
- nested `half_cage` results are reduced to the larger `half_cage` patch;
- free rings are rings not consumed by cage, quasi_cage, or half_cage outputs;
- guest occupancy is only applied to closed cages.


## Output Layout

### Per-frame cage information

Analyze opts in with `--output-type cage-info` or `default,cage-info`; Track always writes the same format. Both engines use one writer and the same physical shared-face cage graph, independent of cluster/phase search. The optional output does not enable ordinary GRO structures.

```text
result_sqq/
  gro/<frame>/cage_info_<frame>.csv
  track/track_state.json, cage_track.csv, cage_event.csv, ...
  sqq_render/...                         # selected Analyze output; Track with coordinates
  track/type_512/
    gro/<frame>/cage_info_<frame>.csv     # filtered target only
    sqq_render/...
    target statistics
```

`all` uses the root-level `gro/` and `sqq_render/` without a `track/all/` duplicate. Non-all targets retain their existing `track/type_*`, `track/phase_*`, or `track/cage_t*` directories. Without an all target, Track does not write a root-level full-system frame list. Every cage-info list uses this layout even for one ordinary GRO/XYZ; other structure outputs keep their existing compact/separated routing.

Each CSV has one complete cage per row and includes frame index/name/time, persistent and local cage IDs, cage type/phase, water and guest identities/counts, center coordinates, existing match diagnostics, `connectivity`, and `neighbor_count`. The redundant `target` column is omitted; the containing directory identifies a filtered selection. `connectivity` is a single CSV cell containing unique, numerically sorted `tID`s separated by commas. A physical shared face connects cages; an edge or vertex alone does not. Full-system neighbors remain in filtered-target rows. Known isolated cages have an empty connectivity cell and count zero. Legacy state without face evidence has `NA` in both fields and raises one warning, never a fabricated zero.

Snapshot/observation records persist optional local neighbor IDs. Missing fields remain readable from earlier JSON/pickle state. The writer reads the ordered observation stream once, builds a local-to-persistent ID map for one frame, validates symmetry, and atomically writes each target's file. Only current-frame row data are materialized; no dense cage matrix or trajectory-wide CSV buffer is built. Every successful empty frame still has a header-only CSV. Failed/invalid tracking groups are reported instead of publishing empty successful lists. Unsafe or colliding frame directory names are rejected.

This replaces the former merged `track/cage_observation.csv`; consumers must switch to `gro/*/cage_info_*.csv`. The in-memory observation API and cross-frame lifetime/event tables remain available. Analyze cage-info and Track all exported from its state use identical columns and values.

### General output routing

One shared job-shape rule owns per-frame placement for both engines and every scheduler. A single ordinary one-frame GRO or XYZ uses the compact frame-root layout. Any trajectory-like input, including one or more XTC/TRR/LAMMPS/DCD paths or a stacked GRO, and any job containing multiple independent GRO/XYZ files uses the separated layout: report/TSV files under `info/` and selected structures under `gro/<frame>/`.

Output selection is positive and engine-preset-specific. The four accepted engine values are:

| Engine value | Default `output.type` |
| --- | --- |
| `00` | `info,sqq-render,summary-csv,summary-detail-csv` |
| `py` | `info,sqq-render,summary-csv,summary-detail-csv` |
| `99` | `info,sqq-render,summary-csv,summary-detail-csv` |
| `cpp` | `info,sqq-render,summary-csv,summary-detail-csv` |

Supported SQQ-Py canonical names are `info`, `cage-info`, `membership-tsv`, `order-tsv`, `f3-gro`, `f4-gro`, `sqq-render`, `gro`, `ring-gro`, `half-gro`, `quasi-gro`, `cage-gro`, `ice-gro`, `cluster-gro`, `summary-xlsx`, `summary-csv`, `summary-detail-csv`, and `cluster-detail`. `gro` expands to the five ordinary ring/half/quasi/cage/ice subtypes. `sqq-render` writes one indivisible four-file visualization package. `cluster-gro` is separate and requires resolved cluster search. `default` expands to the selected engine preset and may be combined with extra types. `all` and `none` are exclusive.

SQQ-CPP accepts `info`, `cage-info`, `gro`, `cage-gro`, `f3-gro`, `f4-gro`, `sqq-render`, `summary-csv`, `summary-xlsx`, `summary-detail-csv`, `default`, `all`, and `none`. `gro` enables the supported ordinary classified cage GRO path. Neither `99` nor `cpp` selects `gro` or `cage-gro` by default. Cluster types are unsupported. `sqq_config_resolved.yaml` is mandatory for every engine value.

For any separated job (multiple standalone GRO/XYZ files, one or more XTC/TRR/LAMMPS/DCD trajectories, or one stacked GRO), the requested root directly owns `sqq_config_resolved.yaml`, `sqq_output_manifest.json`, optional `summary.xlsx`, optional `summary/`, `info/`, optional `gro/`, and optional `sqq_render/`. All per-frame Markdown reports are flat files under `info/`; selected per-frame structures are under `gro/<frame>/`. A single ordinary one-frame GRO or XYZ retains its compact frame-root layout. The render directory contains:

```text
sqq_render/
  sqq_cage.gro              # stable topology and first selected frame
  sqq_cage.xtc              # every selected frame coordinate set and box
  sqq_cage.membership.tsv   # typed frame/center/guest/membership manifest
  sqq_cage.vmd.tcl          # VMD loader and interactive commands
```

Every completed Analyze sequence owns the following tracking state, compatibility tables, and additive statistics independently of `sqq-render`:

```text
track/
  track_state.json
  cage_track.csv
  cage_event.csv
  cage_population.csv
  guest_residence.csv
  lifetime_distribution.csv
  statistics/
    tracking_quality.csv
    lifetime_survival.csv
    cage_lineage.csv
    guest_event.csv
    guest_residence_lifetime.csv
    occupancy_state_lifetime.csv
    occupancy_transition.csv
  network/
    cage_transition_nodes.csv
    cage_transition_edges.csv
    cage_transition_network.png  # optional
```

For 2-26 topology groups, the requested root owns the batch manifest and each `result_<letter>/` owns the corresponding group files, including its own `sqq_render/` when selected. Per-frame Markdown and optional membership/order TSV files are routed to the group's `info/`; selected structure output is routed below `gro/<frame>/`. The same separation rule applies to serial and process-parallel trajectory frames. If `summary-xlsx` and `summary-csv` are both selected, `summary.xlsx` and `summary/` coexist in the same group root.

For more than 26 topology groups, output normalization is replaced by the information-only safety selection for the complete run. The root contains `sqq_config_resolved.yaml` plus `info/*_info.md`; no group directories, summaries, detail CSV, GRO, or `sqq_render/` package is produced. The root manifest records the detected group count, source assignments, warning, requested output types, and effective information-only selection.

The four files in `sqq_render/` are one indivisible visualization package when `sqq-render` is selected. `sqq_cage.gro` contains one standard GRO block: the stable atom topology and coordinates/box of the first selected render frame. YAML `render.atom_scope` defaults to `full`, so this topology and every XTC frame contain all normalized input-frame atoms in original order: water hydrogens, complete guests, additives, environment/wall components, and other retained atoms. `compact` selects only water oxygens and complete guests. Wrapped coordinates are preserved without PBC reimaging. `sqq_cage.xtc` stores coordinates and orthorhombic boxes for every selected render frame with physical times when available. `sqq_cage.membership.tsv` is a sparse typed manifest: `F` records identify each render/source frame and time; `C` records store each cage center, wrapped into the primary orthorhombic box in nm and then converted to angstrom; `G` records map every rendered guest atom to its complete molecule group; `M` records preserve atom-level cage/guest membership plus cage type and optional cage/phase/domain/cluster IDs; and `P` records map rendered atom indices to component role and residue name. Component topology is immutable across one render bundle: finalization derives its canonical signature from render frame 0, rejects a later mismatch, and writes bounded `P` rows only for frame 0. The Tcl reader remains backward-compatible with older bundles by ignoring redundant `P` rows from later frames. Atoms without cage membership are absent only from `M`; full-scope atoms remain present in every XTC frame and are classified through the frame-0 `P` map. Multiple memberships and complete multi-atom guest groups are retained rather than flattened. Finalization validates stable atom identity/order, applies the already completed persistent-ID result when available, and atomically replaces the four destination files from run-private fragments. Analyze and raw Track share this writer under both engines; source Track inherits the imported bundle's topology and atom scope.

Every newly generated Analyze Tcl embeds a comment-only JSON render-package manifest between `SQQ-RENDER-MANIFEST-BEGIN` and `SQQ-RENDER-MANIFEST-END`. It records `schema`, package `kind`, and a general list of actual file `role`, relative `path`, and `required` state. The manifest is stored inside `sqq_cage.vmd.tcl`, so the package remains four files. Tcl path declarations and manifest entries are generated from the same filename arguments.

`sqq vmd [PATH]` discovers recognized SQQ `.vmd.tcl` files without executing them. `PATH` may be omitted, a result/render directory, or a specific script. Manifest paths are resolved relative to the script and checked with file metadata only; required files must exist, be regular files, and be nonempty. Unsafe parent/absolute paths and unresolved template placeholders make a package incomplete. Older Tcl scripts without a manifest use restricted static parsing of their declared SQQ paths. Multiple scripts are sorted by normalized absolute path. Displayed absolute paths use VMD/Tcl-compatible forward slashes; terminal arguments use Windows quoting on Windows and POSIX shell quoting on macOS/Linux. Exit status is `0` when every package is complete, `1` when a recognized package is incomplete, and `2` for an invalid path or no recognized SQQ script.

`sqq vmd -h` adds locator usage above the same command guide printed by Tcl `sqq help`, `sqq -h`, and `sqq --help`; one Python definition generates both outputs.

`sqq_cage.vmd.tcl` resolves its neighboring files relative to the script path and validates the four-file package before renderer initialization. Sourcing prints the shared SQQ Banner followed by `SQQ VMD Renderer: loading files, please wait...`, performs one synchronous membership pass, loads the GRO and XTC with VMD `waitfor all`, validates the frame counts, constructs the default view, and returns only after the renderer is ready or has failed explicitly. This avoids event-loop scheduling overhead and the misleading interval in which VMD appeared idle while no molecule had been loaded. One disposal path closes handles, removes SQQ traces/graphics/representations, and deletes a molecule only when the script owns it. Re-sourcing invokes that path before installing new state. Initialization failure preserves its original error after disposal. Successful initialization prints the ready frame count, default view, concise public command list, and `sqq -h` entry. The user keeps all four files together and sources only the Tcl script:

```tcl
source {path/to/result/sqq_render/sqq_cage.vmd.tcl}
```

The script sets `color Display Background white`, initializes the default opaque cage-all view, and reports `SQQ graph: <effective-mode>` when sourced. Later redraws remain silent unless the effective graph mode actually changes. Its public grammar is:

```text
sqq show <family> <target...> [<family> <target...>]...
sqq color <family> <target...> <VMD-color|ColorID|default>
sqq show label [on|off]
sqq pick center|guest|off
sqq target save
sqq clear
sqq help | sqq -h | sqq --help
```

Families are `cage`, `guest`, `phase`, `cluster`, `domain`, and `component`. In `show`, every family token begins a group and consumes at least one following target up to the next family token; one command may therefore contain several additive groups, such as `sqq show cage 512 guest 512 phase sI`. Cage targets are `all`, a canonical/generic cage label, its delimiter-free alias, or an exact persistent ID such as `t133`; fallback frame-local IDs remain readable when a partial sequence cannot publish Track state. Guest targets reuse the cage target namespace and mean guests assigned to all cages, to a cage type, or to one exact cage ID. Phase accepts `all`, `sI`, `sII`, `sH`, `boundary`, `ambiguous`, `unclassified`, and `isolated`; cluster/domain accept `all` or exact frame-local IDs. Component accepts `all`, `water`, `guest`, `additive`, `environment`, `other`, or an exact residue name. `sqq show component ...` and `sqq color component ...` expose full-frame context without changing the startup view, which remains opaque `sqq show cage all` with context hidden. `color` deliberately remains a one-family command. Bare inferred forms from 0.3.4 remain removed.

Unknown cage, exact cage-ID, guest-selection, cluster-ID, and domain-ID targets are checked against the complete loaded trajectory and rejected. A recognized phase name remains valid when the current frame has no matching members. If cluster analysis was not run, valid phase/cluster/domain category selections simply return no membership.

Default cage colors are stable:

| Cage type | VMD ColorID | Default color |
| --- | ---: | --- |
| `5¹²` | 7 | Green |
| `5¹²6²` | 0 | Blue |
| `5¹²6³` | 1 | Red |
| `5¹²6⁴` | 3 | Orange |
| `5¹²6⁸` | 11 | Purple |
| `4³5⁶6³` | 10 | Cyan |
| Other cage types | 2 | Gray |

The renderer stores the active view as deduplicated family/target state. On source or reset, it contains a synthetic, replaceable `cage all` default. The first `sqq show ...` replaces the default; each later `show` merges every supplied family group without clearing existing layers. Labels are an independent state and default off; `sqq show label` toggles them unless an explicit `on`/`off` is supplied. `sqq pick center` and `sqq pick guest` are mutually exclusive modes. Center mode draws one yellow graphics sphere and pickpoint for each current-frame cage center and enters VMD Atom Label mode, because Query mode only prints information and does not dispatch the graphics callback required by SQQ. The callback tag is read from VMD pickpoint metadata instead of assuming it equals the graphics ID. Selecting a yellow center identifies the exact cage, while water-atom clicks are ignored. Guest mode enters VMD Pick mode, maps any picked guest atom to its complete molecule, then highlights the molecule and every cage membership; a guest with no cage membership clears the transient selection and is not highlighted. Both modes make the unselected context transparent. A persistent yellow DynamicBonds layer highlights selected cages, while guest mode adds a persistent orange CPK layer for the selected guest. Pick callbacks update these layers with `mol modselect` and do not delete the representation currently owned by VMD's mouse event. `sqq target save` atomically writes the selected persistent cage ID or IDs to `sqq_target.txt`. `sqq pick off` leaves SQQ pick mode but does not restore the previous VMD mouse mode. A frame change clears the transient selection and rebuilds the current-frame centers, guest map, and view while retaining the chosen pick mode. `sqq clear` removes custom selection, color, label, and pick state and restores opaque `cage all`.

Multi-atom guests retain the complete molecule, and one guest may belong to several cages. Cage representations use DynamicBonds; guest representations use CPK. Cage and guest colors have independent override maps. Cross-family rendering always follows `phase -> cluster -> domain -> cage -> guest`, so guests remain visible regardless of command order. This family order is separate from the cage-topology order: a single cage layer uses a 0.125 angstrom cylinder radius (0.250 angstrom diameter); multiple cage layers remain bounded from 0.125 through 0.130 angstrom and are ordered as nonstandard below `512 < 51262 < 51263 < 51264 < 435663 < 51268`, with exact-ID highlights last. Cage identifiers use persistent Track IDs when state publication succeeds; cluster and domain identifiers remain frame-local.

The renderer builds only the current frame when initialization completes. It assigns a stable name to each SQQ semantic layer, identified by family/object/color rather than frame, and creates a previously unseen layer only once. A frame trace recomputes current-frame membership and applies `mol modselect` to the existing layer, using `none` when that layer has no members; it does not run a complete-trajectory rendering pass or `mol delrep`/`mol addrep` for a frame-only redraw. The same rule applies to persistent pick-highlight layers. The former unbounded frame-by-representation atom cache is replaced by current-frame selection data, component topology metadata is retained once for frame 0, and Tcl array lookups provide constant-time target de-duplication and representation registration. The renderer snapshots actual GUI style changes and keys the reusable prototype by scope, family, cage type, and radius tier; a compatible semantic layer first created on a later frame inherits representation, color, and material without scanning all frames. Consequently, changing a DynamicBonds radius, color, or material in VMD's Graphics Representations window affects an existing layer in both earlier and later frames and supplies the prototype for compatible later-created layers. Explicit SQQ view/style changes or `sqq clear` may intentionally rebuild or reset affected SQQ layers; user-created representations are preserved. Track initialization constructs one Tcl target list and invokes one view/render update instead of repeatedly redrawing fixed-size ID chunks. Frame traces keep at most one pending idle callback, so rapid animation updates coalesce to the final frame. Re-sourcing uses the unified ownership-aware disposal path and installs one clean callback set before resetting color/selection/representation state.

Per-frame output folders keep the configured grouped/flat structure for ordinary category files. Generated GRO paths and title lines use ASCII-only structure labels (`5^12`, `5^126^2`, `hc_5r_5^5`, and similar); Unicode superscripts/subscripts remain display-only in Markdown and main summaries.

Analyze and Track hold a nonblocking process lock on the resolved output root for the complete run. After successful publication and lock release, SQQ removes only the `.sqq.lock` file carrying that run's ownership token. Failed or interrupted runs retain the lock file for diagnosis. Atomic output-root reservation prevents concurrent invocations from selecting the same numbered sibling. Multi-GRO topology groups each receive a separate run workspace under their own result root.

Each invocation writes visualization fragments to a unique private staging directory and passes that exact path to every serial, thread, and process worker. Finalization sorts all manifests, then reads every fragment GRO exactly once in frame order: the same parsed lines are validated (record count, declared atom count, annotation column), provide the topology GRO for the first frame, yield that frame's membership rows, and yield its XTC coordinates and box, so the membership TSV and XTC are written frame by frame side by side. Temporary GRO/XTC/TSV/Tcl files are created in the destination filesystem and published with atomic replacement. The SHA-256 digests of the topology GRO, the membership TSV (after the persistent-ID rewrite), and the Tcl script are computed from the bytes as they are written; the XTC is hashed once after MDAnalysis closes it. The resulting `RenderBundle` carries those digests together with the atom count and the topology identity, so Analyze-side provenance does not re-read the published package except for one structural pass over the membership TSV. Cleanup retries transient `ENOTEMPTY`, `EBUSY`, `EACCES`, and `EPERM` errors with bounded backoff. Failure to remove staging after a successful publish is nonfatal: SQQ reports the retained directory and preserves finalized output. Scientific or validation failures remain fatal, and cleanup cannot replace the original exception.

Non-render per-frame output follows the same transaction boundary. A worker writes the selected info, membership/order TSV, F3/F4 GRO, and ordinary/category GRO files below a run-private frame directory. Only a fully successful frame is moved into its final `info/` and `gro/<frame>/` destinations. A failed writer discards the staged frame, including empty directories, without exposing a partial frame bundle.

Before creating run state, Analyze and Track reserve an output root. A missing or empty requested path is used directly. If that path already exists and is nonempty, SQQ atomically reserves the first available sibling named with `_001`, `_002`, and so on. It never cleans, overwrites, or mixes a new run into that pre-existing nonempty directory. The requested and resolved paths plus the automatic-rename flag are stored in resolved run metadata, and the terminal `Output` row shows the effective path. Multi-topology outputs remain owned through the one manifest at the resolved root, including their `result_A` ... `result_Z` paths.

Run-private fragment workspaces remain separately scoped by unique identifiers. Ownership-manifest paths are validated as relative and inside the resolved output root; invalid, absolute, parent-traversing, or out-of-root entries are ignored.

All engine presets default to per-frame info, the four-file `sqq_render/` package, and main and detail CSV reports. Ordinary/category/cluster GRO files are not default output. Select `summary-xlsx` explicitly for a workbook. `summary-csv`, `summary-detail-csv`, and `cluster-detail` write disjoint CSV filenames under `output.summary_csv_dir`, which defaults to `summary`.
`cluster-detail` separately owns `hydrate_domain.csv` and `hydrate_cluster_detail.csv`. Explicit `cluster-detail` and `cluster-gro` require resolved cluster search on. Cluster search populates selected info and main-summary outputs without adding an unselected output type. Every engine preset requires `cluster-gro` explicitly through YAML `output.type`. Search off writes no cluster files. If no per-frame type remains selected, the pipeline removes an empty frame directory.

Per-frame output folders use the default grouped structure:

```text
frame_name/
  frame_name_info.md
  frame_name_order_parameter.tsv  # with order-tsv and selected F3/F4/Q_l
  order/
    frame_name_f3.gro           # with f3-gro and selected F3
    frame_name_f4.gro           # with f4-gro and selected F4
  ring/
  half_cage/<type>/
  quasi_cage/<type>/
  cage/<type>/
  ice/
  hydrate_cluster/                    # when cluster-gro is selected
    frame_name_cluster_sI.gro
    frame_name_cluster_sII.gro
    frame_name_cluster_sH.gro
    frame_name_cluster_boundary.gro
```

`summary-xlsx` and `summary-csv` use the same main-table builder. SQQ-Py includes `summary`, optional `failures`, the effective connection table, `ring`, `half_cage`, compact `quasi_cage`, `cage`, optional `hydrate_cluster`, selected `order_parameter`, `ice`, and `detail_index` when detail files exist. SQQ-CPP includes the applicable subset: `summary`, optional `failures`, `cage`, selected `order_parameter`, and optional `detail_index`. XLSX writes sheets; CSV writes one UTF-8-SIG file per table under `summary_csv_dir` (default `summary/`). The dashboard contains the compact configuration and min/mean/max analysis results; failure and detail-index tables keep their own row units. Failure details are always retained in `sqq_config_resolved.yaml`.

The explicit `f3-gro` and `f4-gro` outputs use the shared Python writer after either engine has produced `F3F4Result`. A matching order parameter must be selected. For each parameter, the writer selects exactly the waters whose per-water value is defined, expands each oxygen to the full `Water.atoms` tuple, preserves source atom order and the frame box, and annotates only the oxygen. The fixed-width atom prefix occupies columns 1-44; the existing three velocity fields occupy columns 45-68 when present and are otherwise blank; `; SQQ F3=<value>` or `; SQQ F4=<value>` begins at column 69. Values use eight decimal places. With grouped layout the files are `<frame>/order/<frame>_f3.gro` and `<frame>/order/<frame>_f4.gro`; separated multi-frame/multi-file output adds the leading `gro/`. `output.write_empty_file` controls zero-valid-water files. These writers expose existing values only and do not alter graph construction or F3/F4 calculation.

The SQQ-CPP main summary deliberately contains only applicable tables: `summary`, optional `failures`, `cage`, selected F3/F4 `order_parameter`, and `detail_index` when detail CSVs exist. Its default `summary-csv` writes these as independent files, while explicit `summary-xlsx` writes the same mapping as workbook sheets. Default `summary-detail-csv` adds `cage_occupancy.csv` and `cage_isomer.csv` in the same `summary/` directory. Ring/connection diagnostic tables, half/quasi, cluster, and ice are omitted from the native schema. If no selected guests exist, the dashboard and per-frame info state that occupancy was not evaluated.

Each per-frame `*_info.md` report is optimized for inspection rather than plotting:

- Frame Information begins `sqq version`, `SQQ engine`, `date & time`, `source`, input provenance, `frame`, and `time_ps`; the engine value is normalized to `sqq-py` or `sqq-cpp`, never `py (sqq-py)`;
- the Ring table shows only report-selected ring sizes, with `total` primitive-ring counts, final `free` ring counts, and a sum row for both columns;
- Half Cage and Quasi Cage omit internal `hc_`/`qc_` prefixes, aggregate each composition on a parent row, and list exact isomers on synchronized child rows;
- Cage combines composition totals and structural isomers in one vertical table: each cage composition is a parent row, and observed isomers are synchronized child rows below it;
- Quasi Cage Isomer Description gives one explanation row for each observed quasi-cage isomer, including the base ring and L1/L2/L3 ring sequence;
- Cage Isomer Description gives one explanation row for each observed cage isomer, including face composition and the 6-ring face adjacency pattern;
- Cage Occupancy remains separate because it describes guest assignment, not topology; it uses one cage type per row and dynamic exact guest-composition columns in source guest order;
- when resolved cluster search is on, one compact `Hydrate Cluster` hierarchy follows the cage sections; exact IDs remain in optional `cluster-detail` CSV files, and native sI/sII/sH/boundary structures remain in selected `cluster-gro`;
- hierarchy labels use short tree symbols, and Markdown source tables are padded using Unicode display width so their pipe columns align;
- explicit overrides change later effective-setting rows without hiding the selected engine; SQQ-Py also records resolved `find_cluster`, while SQQ-CPP omits that inapplicable row;
- SQQ-CPP retains Molecules, active connection coordination, Cage, Cage Isomer Description, occupancy status, selected F3/F4, and Warnings, but omits Ring, Half Cage, Quasi Cage, Hydrate Cluster, Hydrate Nucleation, and Ice sections.

The optional `summary-xlsx` workbook and `summary-csv` directory keep plotting-oriented frame-analysis tables with one input file or trajectory frame per row; dashboard, failure, and detail-index tables use their metadata-specific row units. Their `hydrate_cluster` table reports mutually exclusive classified, boundary, ambiguous, and unclassified cage counts. Their `quasi_cage` table aggregates exact isomers into composition-level columns such as `5r_5²6³`. `summary-detail-csv` writes `cage_occupancy.csv` and `cage_isomer.csv` for both engines, plus `quasi_cage_isomer.csv` for SQQ-Py. With cluster search and `cluster-detail`, `hydrate_domain.csv` and `hydrate_cluster_detail.csv` are added. All main/detail/cluster CSVs share `summary_csv_dir` and have disjoint filenames. Cluster detail includes the four category ID groups and `boundary_composition`; domain detail uses `external_boundary_contact_count` and `external_boundary_contact_ids` for direct external adjacency. `detail_index` records only generated detail CSV files. `cage_isomer.csv` defaults to nonzero isomer rows plus per-frame totals; YAML `output.cage_isomer_row = all` restores the full zero-filled matrix. Public motif output is not written. The `order_parameter` table reports only selected F3/F4 mean/count pairs, selected `qN` mean/count pairs, and selected MCG/DHOP largest clusters. Matching focus-water mean/count columns are added only when `order_parameter.focus_water` is non-empty. MCG without a configured guest remains `N/A`. `order_parameter.enabled: []` or `--order-parameter none` omits the table. Output type `order-tsv` contains only selected per-water F3/F4/Q_l columns; MCG/DHOP remain frame-level outputs, so a hydrate-only selection does not create an otherwise empty `*_order_parameter.tsv`.
Summary generation records all table dimensions and write/format/save timings in `run.summary_write`. Exact quasi isomers are carried as sparse records until `quasi_cage_isomer.csv` is built, avoiding a summary DataFrame column for every observed isomer; composition-level quasi counts remain in the compact tables. Main CSV, `summary.xlsx`, every detail CSV, and `sqq_config_resolved.yaml` are written through same-directory temporary files and atomically replaced after success. Detail CSV replacements/removals commit as one recoverable bundle. Stale CSV cleanup is confined to known SQQ-generated filenames inside the configured `summary_csv_dir`; unknown files are preserved. Known files in the retired default `summary_detail/` directory are removed during migration. Before any table is handed to pandas Excel output, SQQ checks the 1,048,576-row and 16,384-column workbook limits and reports an actionable error for an unexpected oversize compact sheet. For an analysis sheet above 200,000 cells or 128 columns, Excel keeps header style, filter, freeze pane, and fixed widths but skips per-body-cell formatting and broad auto-width scans. This I/O policy does not change values, row/column schemas, or CSV selection.

Summary publication is one recoverable transaction over the selected XLSX, main CSV, detail CSV, and cluster-detail CSV. All replacements are prepared before commit; if construction or publication fails, staged files are removed rather than exposing a mixed generation. Existing nonempty result roots, including prior `result_A`-`result_Z` layouts, remain untouched because the new invocation publishes into its separately reserved root.

## Current Limits

- The implemented PBC path remains orthorhombic. Non-orthogonal/triclinic GRO boxes and trajectory cell angles are detected and rejected; conversion must occur before SQQ analysis.
- SQQ-CPP is intentionally limited to graph, internal chordless 4/5/6 rings, cage topology/isomer/occupancy, and F3/F4. The SQQ-Py engine is required for public rings, half/quasi, cluster, ice, Q_l/MCG/DHOP, legacy per-frame VMD, or TSV output. The full-frame-by-default GRO/XTC/membership-TSV/Tcl renderer is shared by both engines.
- XYZ input has configurable coordinate scaling but no periodic box metadata.
- Cage detection supports 4/5/6 faces only; 7-member rings remain available for ring and quasi_cage analysis.
- Hydrate domains are per-frame topological regions; temporal grain tracking and crystallographic orientation matching are not implemented.
- Cage Track follows cage identity and records each observation's phase labels; it does not assign a persistent identity to a whole hydrate domain, cluster, or crystallographic grain.
- `sqq track --source` cannot reconstruct pre-cage water/ring/patch history because Analyze state stores compact cage snapshots. Use raw-input Track for a persistent-ID precursor history.
- Raw Track accepts one trajectory or one stacked GRO physical system. Multiple incompatible Analyze groups must be selected through one explicit `result_A`/`result_B` source directory.
- Hydrate phase classification depends on the detected cage/search scope but not on YAML `cage.report_type`; changing ring search sizes, cage face limits, or detection thresholds can still change the available topology.
- Boundary membership is a per-frame first-layer topological classification; transition-path kinetics, temporal domain tracking, and crystallographic orientation matching are not implemented.
- Cluster GRO output preserves original wrapped coordinates and the original box rather than reimaging each category; periodic or percolating structures may therefore retain unavoidable cross-box seams in a single-copy file.
- Default `quasi_cage.search_policy = bounded` is not exhaustive for large outer-layer components. Opt-in `exact` enumerates connected subsets but remains subject to explicit candidate and state limits.
- Automatic process workers parallelize independent GRO/XYZ files or selected frames of one indexed XTC/TRR/LAMMPS trajectory. Multiple GRO topology groups share one pool rather than consuming workers group by group. Worker counts are based on physical cores with one physical core reserved for the system; topology search inside one individual frame remains single-process.
- CHILL-style ice classification is implemented, but separate atomistic Ih/Ic stacking assignment can be refined later.
- MCG is meaningful only for guest residue names selected in `hydrate_order.mcg_guest_resname`; other guest species are not silently treated as methane.
- Published DHOP transition-state thresholds are model- and condition-dependent; SQQ reports the descriptor and does not assign a universal critical-nucleus threshold.
