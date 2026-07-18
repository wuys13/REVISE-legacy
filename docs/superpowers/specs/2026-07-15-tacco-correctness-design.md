# TACCO Correctness Repair and Benchmark Design

Date: 2026-07-15

Base revision: `origin/sl@148347e9b3346411d297bf203c6d62702c3b9a1d`

Working branch: `codex/fix-tacco-integration`

## 1. Purpose

This change repairs confirmed correctness defects in REVISE's POT/TACCO integration and then measures their effect with a reproducible CFFF benchmark. It does not tune TACCO, remap POT hyperparameters to TACCO, recalibrate annotation confidence, or invent replacement benchmark data.

The benchmark comparison has three regimes:

1. `POT/POT`: POT global anchoring and POT local refinement.
2. `TACCO/POT`: TACCO global anchoring and POT local refinement.
3. `TACCO/TACCO`: TACCO global anchoring and TACCO local refinement.

Posterior conditioning remains enabled in `cost` mode. TACCO is invoked with its package defaults in both global and local paths.

## 2. Verified Problems and Scope

### 2.1 Active correctness defects

The following defects are exercised by the current code or benchmark fixtures:

- Gene-imputation transport columns use the label order produced by `get_dummies`, while merged subcluster expression rows use first-occurrence order. The imputation kernel consumes both by integer position. The current CFFF fixture mismatches in all 10 tested panel-by-cell-type combinations.
- The sp-SVC benchmark, sp-SVC application, and sc-SVC SR application pass graph similarity, or an increasing transform of similarity, to an OT solver that minimizes cost.
- All three benchmark runners hard-code POT for local OT, so `local_ot.method: tacco` validates successfully but is silently ignored across all six benchmark routes.
- The unified pipeline passes prediction and ground truth to `compute_metric` in reverse order. With normalized evaluation this principally changes the NRMSE denominator.

### 2.2 Confirmed conditional defects

These defects have exact code-level or synthetic reproductions, although the current frozen fixtures do not trigger every one:

- Padded or zero-connectivity neighbor slots can enter OT and expression aggregation. A row with no usable coupling can be replaced by zero or by an arbitrary padded donor instead of preserving its original expression.
- TACCO writes the requested result to the exact `result_key`, but REVISE currently prefers a pre-existing `PD_of_ST_unit` key. A stale key can therefore replace the new result.
- SR allocation drops posterior column labels with `.values` before multiplying by reference profiles built in a separately sorted order.
- `tc.utils.solve_OT` can return a finite, nonnegative, all-zero coupling after numerical underflow. The current validator accepts this even though it violates the requested balanced marginals.

### 2.3 Findings that are not code defects in this change

- `sc_svc_sr_benchmark.py` already converts similarity to `1 - similarity/max`. It will be routed through the shared helper for consistency but its direction is not repaired as a new defect.
- TACCO 0.5.0 rejects non-count-like spatial input, but does not reject a log-normalized reference. A log reference is nevertheless consumed under count/read semantics and confounds algorithm comparison. This is treated as a benchmark input-contract issue, not as evidence that TACCO's API rejects both inputs.
- POT global anchoring is unbalanced while default TACCO global annotation is semi-balanced and includes TACCO's own normalization/bisection behavior. Confidence differences between them are expected method differences and will be reported, not calibrated away.
- `batch_effect:50_3` and `spot_size:50` are byte-identical for the selected case. `gene_panel` and `gene_dropout` are also byte-identical and currently share the same no-op confounding path. The benchmark will expose these duplicates rather than fabricate distinct data.

## 3. Architecture and Component Changes

### 3.1 Label-aware alignment

Transport and posterior matrices must retain labels until the last numeric operation.

For gene imputation:

1. Build the OT coupling as a labeled `DataFrame`.
2. Merge single-cell subclusters.
3. Extract merged subcluster labels in the exact expression-row order.
4. Fail if either side contains duplicate labels, if label sets differ, or if an expected label is missing.
5. Reindex coupling columns to the merged expression-row labels.
6. Rename the aligned columns to the merged AnnData observation names only after semantic alignment is complete.

For SR allocation:

1. Require a labeled posterior `DataFrame`; an unlabeled array is rejected because category identity cannot be proven.
2. Normalize the existing `/` versus `_` spelling convention on both sides.
3. Reject normalization collisions, duplicate labels, missing labels, and extra labels.
4. Reindex posterior columns to the reference-profile row order before converting either object to NumPy.

The behavior is fail-fast because silently guessing category order can produce plausible but scientifically incorrect expression.

### 3.2 Similarity-to-distance conversion

A shared backend helper will implement the graph-similarity contract:

- Input is a two-dimensional similarity matrix and an explicit valid-neighbor mask.
- Valid similarities must be finite and nonnegative.
- A single maximum over all valid entries in the active cost block is used. Valid entries are converted to `1 - similarity/global_max_valid_similarity` and clipped to `[0, 1]`.
- Posterior cost conditioning is applied only after this conversion.
- Conditioned valid costs are not rescaled or shifted a second time. This preserves the already-correct sc-SVC SR benchmark scale and avoids changing transported mass in unbalanced POT.
- Invalid entries are restored to positive infinity after conditioning. Both POT and TACCO 0.5.0 were verified on CFFF to map positive-infinite cost to exactly zero Gibbs-kernel/coupling support in feasible examples.
- Rows or targets without any valid neighbor are excluded from the OT solve and preserved exactly in the output.
- An empty active block is skipped. A block whose valid similarities are all zero is also treated as having no valid edges because top-k construction defines validity as strictly positive connectivity.

This shared flow replaces raw similarity and `1/(1-similarity)`. Positive infinity is used only as an explicit support mask; at least one finite valid entry is required for every positive-mass source or target passed to a solver.

### 3.3 Valid-neighbor propagation and expression fallback

Top-k construction will select nonzero graph edges only. Neighbor indices, similarities, marginal contributions, and the validity mask are created together so padded storage never becomes a semantic edge.

The local OT wrapper receives the validity mask in the same orientation as its source-by-target cost. Callers iteratively prune zero-mass or unsupported source/target rows and columns until the active support stops changing, and retain index maps for expanding the solved coupling back to its original shape. Removed targets preserve their original expression; removed sources are excluded from the active prior. POT receives the sliced active masses in their original units to preserve its existing unbalanced behavior. TACCO normalizes each active marginal to sum to one, matching the existing TACCO wrapper and the package's balanced default. The wrapper writes positive infinity outside the stabilized support only after distance construction and posterior conditioning, then passes the hard-masked cost to both solvers. After solving OT:

- Coupling entries for invalid neighbor slots must be zero within `atol=1e-12`; otherwise the solve fails. They are set to exact zero only after that assertion.
- Each observation is normalized over valid coupling only.
- If there is no valid neighbor or valid coupling sums to zero, the original expression row is preserved exactly, including when reconstruction alpha is 1.

`GraphAggregateKernel.run` will accept an optional `valid_neighbor_mask` with the same observation-by-neighbor shape as `neighbor_idx_matrix`. It will reject shape mismatches. Zero-weight rows use an identity/self fallback, not a uniform distribution over padded indices.

Default TACCO local OT is balanced, so a hard support mask can produce a marginal-validation failure. REVISE does not infer feasibility from residuals alone: TACCO 0.5.0 may enter continuation only after a sparse HiGHS linear program proves the normalized hard-support transport problem feasible. HiGHS infeasibility, an indeterminate LP status, or any numerical warning fails closed. The mask is never softened and the solver never falls back to POT. Validation raises an error containing marginal residuals and support counts.

### 3.4 Native benchmark solver routing

The three benchmark configuration dataclasses and their adapters will carry `rec_ot_method` from `local_ot.method`. The sp-SVC, sc-SVC SR, and sc-SVC imputation benchmark runners will all call the existing `solve_local_ot` entry point.

Routing rules are:

- `pot`: require and forward the existing POT regularization values.
- `tacco`: call `tc.utils.solve_OT` with normalized marginals and the cost matrix only. POT parameters are not translated or forwarded.
- TACCO with posterior `reference` conditioning is rejected explicitly because the local TACCO wrapper does not support POT's reference-measure argument.
- Posterior `cost` conditioning remains supported and is the benchmark setting.

The external CFFF harness instruments the configured method, actual method, call count, finite valid-cost range, hard-mask size, coupling total, and solver elapsed time; this repair does not add a permanent telemetry API. A requested TACCO benchmark fails if any local call is routed to POT. It also asserts for every case that the merged configuration and executed conditioning branch are both posterior `cost` mode.

### 3.5 TACCO result and coupling contracts

Global anchoring will read only `obsm[cell_type_col]`, the same key passed to TACCO as `result_key`. It will not scan unrelated keys or prefer `PD_of_ST_unit`.

Before assigning labels, it will verify in this order:

- the result is a labeled `DataFrame`;
- its index is unique, has no missing or extra ST observation names, and is then explicitly reindexed to the ST observation index;
- its columns remain unique after conversion to string labels, have no missing or extra labels, and are then reindexed to the first-observed order of the actual non-null reference labels after those labels are also converted to strings; unused categorical levels are ignored;
- its values are finite and nonnegative;
- every row has positive posterior mass.

For local TACCO coupling, validation uses normalized active marginals and the empirically verified TACCO-default tolerances below:

- absolute total-mass error no greater than `1e-6`;
- total coupling mass on invalid support no greater than `1e-12`;
- source-marginal L1 error no greater than `1e-2` and source maximum absolute error no greater than `5e-3`;
- target-marginal L1 and maximum absolute errors no greater than `1e-6`;
- any TACCO `Numerical errors at iteration ...` warning is a failure.

These thresholds retain a CFFF feasible stress case whose default 1,000-iteration solve had source L1 error `0.00713587`, while still rejecting empty-support and Hall-conflict examples. The same checks must pass a real-data smoke case before the full benchmark. If they do not, the cause is investigated rather than silently loosening a threshold. These balanced-marginal checks apply only to TACCO's default local solver; they are not imposed on POT's unbalanced solution.

A call-signature spy verifies that global TACCO still receives only the two AnnData objects, the annotation key, and `result_key`; no TACCO algorithm hyperparameters are supplied. A separate spy performs the equivalent default-call assertion for local `tc.utils.solve_OT`.

### 3.6 Metric argument order

The unified evaluation call will use `compute_metric(gt, pred, ...)`. A focused test will assert object identity at the call boundary and a numeric test will verify that NRMSE uses the ground-truth mean in its denominator.

## 4. Data and Benchmark Design

### 4.1 Raw reference for segmentation and bin2cell

The current log-normalized reference can be inverted exactly because it is a Seurat LogNormalize transform with retained `nCount_RNA`:

```python
counts = round(expm1(X) * nCount_RNA / 10000)
```

A derived reference will be created under the isolated CFFF benchmark root. The original file is never overwritten. Conversion is sparse-safe: copy `X` to CSR, apply `expm1` only to `X.data`, multiply each nonzero by its row's `nCount_RNA / 10000` factor using CSR row indices, round the nonzero data, and never densify the full matrix. The derivation manifest records:

- source path and SHA256;
- formula and target-sum constant;
- shape and nonzero count;
- maximum distance to the nearest integer;
- maximum row-sum error against `nCount_RNA`;
- cross-check against the existing raw-count reference for the 24,620 shared cells.

Before the cross-check, both objects must have unique observation and gene names. They are explicitly reindexed to the same shared observation names and the same 18,071 gene names; only then is the sparse difference computed. Acceptance requires maximum integer residual and row-sum error no greater than `1e-8`, plus `difference.nnz == 0` on the aligned shared cells. All three OT regimes use the same derived raw reference so solver comparisons are paired.

### 4.2 Benchmark matrix

All six public benchmark task names are executed because the requested report is task-by-task:

- segmentation;
- bin2cell;
- batch_effect;
- spot_size;
- gene_panel;
- gene_dropout.

Each runs under the three regimes, producing 18 named outcome contracts. The accepted full matrix is 17 metric successes plus one proven no-metric outcome: `bin2cell/TACCO-TACCO` is mathematically infeasible for the frozen 50-by-938 active hard support. This outcome is accepted only when the case identity, full-phase failure payload, exact production error prefix, source/config/fixture pairing, TACCO telemetry, and two fixed diagnostic SHA256 values all match. Every other missing or failed case remains a hard failure. The report also groups byte-identical task pairs and identifies 12 independent task-regime names; duplicate task names remain visible but count once in aggregate scientific conclusions.

No replacement dropout fixture, batch sweep, or spot-size sweep is created in this repair.

### 4.3 Reproducibility

Every run records:

- Git commit and patch hash;
- Python and package versions, including POT and TACCO;
- input and derived-fixture hashes;
- merged configuration;
- requested and observed global/local solvers;
- random seed and deterministic settings;
- wall-clock runtime and peak memory when available;
- output hashes and failure traceback.

The accepted bin2cell N/A additionally binds the float64 HiGHS diagnostic (`58fd492b...`) and the K50/K14 Hall/rank-prefix diagnostic (`634ac342...`) by fixed paths relative to the CFFF root. The latter proves K50 max-flow deficiency and records that truncating to K14 would delete 36 of 50 ranks and change donor weights, so rank truncation is not treated as a transparent numerical repair.

Intermediate and generated benchmark artifacts stay on CFFF and are not committed to Git.

## 5. Testing Strategy

Tests execute on CFFF, not on the local machine. Reviewer-hidden test sources remain untracked.

### 5.1 Focused unit tests

The focused suite covers:

- gene-imputation label reorder, missing label, and duplicate label;
- SR posterior reorder, separator normalization, collision, missing category, and unlabeled-array rejection;
- 2-by-2 similarity-to-distance direction for both POT and real default TACCO;
- one-valid-neighbor plus padded extreme donor;
- no-valid-neighbor and zero-valid-coupling exact expression fallback at alpha 1;
- stale `PD_of_ST_unit` versus newly written TACCO result key;
- native solver routing for all three benchmark strategies and all six task routes;
- global and local TACCO default call signatures with no POT parameter mapping or TACCO tuning arguments;
- actual posterior-cost branch execution with no reference-measure conditioning;
- TACCO balanced marginal validation, including an all-zero coupling rejection;
- hard-mask feasible support and marginal-validation failures, with exactly zero invalid-edge coupling;
- an all-valid sc-SVC SR benchmark golden case proving the shared helper matches the pre-existing correct `1 - similarity/max` behavior;
- metric argument order and NRMSE denominator.
- aggregator fail-closed acceptance of the unique bin2cell infeasibility outcome, 120-row accounting, global-only bin2cell deltas, and scope-correct macro counts;
- cross-regime input pairing for every task, including self-consistent fixture/config hashes, equal non-solver configuration, and equal derived/cache inputs;
- pair-specific finite-gene intersections for global, full, and local metric deltas when regime finite masks differ;
- live hash-bound H5AD pairing that separates observation order from observation-set equality while retaining both gene-order and gene-set gates.

### 5.2 Functional and regression checks

Before the full benchmark, CFFF runs:

1. package import and registry/config routing checks;
2. the focused unit suite;
3. one small real-data smoke case for each of the three benchmark strategies under POT and TACCO local OT;
4. the repository's structural/full-regression validators if present in the CFFF source snapshot; otherwise the equivalent route-manifest and output-contract checks in the external harness.

No benchmark is accepted merely because it exits successfully. Seventeen metric-success cases must produce valid H5AD files, finite metrics, the requested solver telemetry, and expected dimensions. The sole exception is `bin2cell/TACCO-TACCO`, which must exit nonzero with the exact proven-infeasible contract; it must not fabricate an H5AD or metric.

### 5.3 Full benchmark report

The report contains exactly 120 task/regime/output/metric accounting rows: 116 computed rows and four explicit N/A rows for the single bin2cell output under TACCO/TACCO. For every named task and regime, it includes:

- PCC mean and finite-gene count;
- SSIM mean and finite-gene count;
- MSE mean and finite-gene count;
- NRMSE_GT mean and finite-gene count;
- absolute and percentage change from `POT/POT`;
- global label accuracy when ground-truth labels are available;
- observation and gene counts;
- global/local solver calls;
- invalid-slot ratio, no-valid-neighbor count, and zero-valid-coupling fallback count;
- wall-clock runtime, peak memory when available, and failure status.

Bin2cell retains the paired POT/POT-versus-TACCO/POT global delta. TACCO/TACCO-versus-POT/POT and TACCO/TACCO-versus-TACCO/POT local deltas are N/A. Macro summaries use four independent fixtures for the global switch and only the three fully observed fixtures (segmentation, batch_effect, and gene_panel) for the local switch.

Before comparing outputs, every task must prove that all regimes use self-consistent and equal fixture records, equal derived/cache inputs where applicable, self-consistent gene-cache digests, and an equal merged configuration after removing only solver choices and I/O paths. Cross-regime output pairing then reads every live hash-bound H5AD and requires unique identifiers. Observation order and observation-set equality are reported separately: compared regimes may differ in concatenation order, but their sorted observation-set hashes must match, and each output observation set must equal its ground-truth intersection. Live gene order and gene sets must both match across regimes.

Metric CSV vectors are independently aligned by unique `Gene` identifiers, so their row order may differ but their gene sets may not. Each reported contrast uses its own pairwise finite-gene intersection: POT/POT versus TACCO/POT for the global delta, POT/POT versus TACCO/TACCO for the full delta, and TACCO/POT versus TACCO/TACCO for the local increment. A third regime must not remove a gene that is finite in the two regimes actually being compared.

The summary distinguishes algorithm effects from duplicate-task evidence and input-scale corrections. Previous segmentation/bin2cell TACCO numbers using the log reference are marked invalid for algorithm comparison.

## 6. Error Handling

The repair favors explicit errors over silent scientific misalignment:

- Unsupported solver names raise `ValueError`.
- TACCO local OT with posterior reference-measure conditioning raises `ValueError`.
- Category duplicates, collisions, missing/extra labels, or unlabeled posterior arrays raise `ValueError` with the offending labels.
- Invalid similarity, mask, coupling, or index shapes raise `ValueError` with expected and actual shapes.
- TACCO posterior rows with zero mass and TACCO local couplings with invalid balanced marginals raise `ValueError`.
- A TACCO hard-mask marginal-validation failure raises `ValueError`; the mask is never softened and never triggers a POT fallback.
- An observation with no valid graph neighbor is not an exception; it is preserved exactly and counted in telemetry.

## 7. Branch and Publication Boundaries

- Implementation starts from the clean `origin/sl` base in `codex/fix-tacco-integration`.
- The existing `codex/unified-reconstruct-tacco` worktree and its uncommitted files are not touched.
- Only package-source correctness changes are candidates for later integration into `sl`.
- `reconstruct.py`, raw/derived data, benchmark outputs, local test files, `SMI/`, and `tools/local_validation/` are outside the `sl` source patch.
- Nothing is pushed or merged into `sl` without a separate explicit request.

## 8. Acceptance Criteria

The repair is complete only when all of the following hold:

1. Focused CFFF unit tests pass, including real default-TACCO direction and marginal tests.
2. Six benchmark routes honor `local_ot.method` without any silent POT fallback.
3. Label-alignment tests prove semantic rather than positional mapping.
4. Padded neighbors cannot influence reconstructed expression, and zero-valid rows preserve input exactly.
5. Derived segmentation/bin2cell raw reference passes all inversion and cross-reference assertions.
6. All 18 named outcome contracts are satisfied: 17 complete metric successes and one strictly proven `bin2cell/TACCO-TACCO` N/A. A transient CFFF/platform failure is recorded and retried; any other code, routing, solver-support, evidence-hash, or data-contract failure is rejected.
7. The final report presents 120 accounting rows, every computable task/metric, four explicit N/A rows, duplicate-task status, finite counts, runtime, solver telemetry, global/local macro scopes, and infeasibility evidence.
8. An independent code review finds no unresolved correctness issue in the changed scope.

## 9. Non-goals

This change does not:

- tune TACCO or make TACCO imitate POT;
- change posterior conditioning away from `cost`;
- normalize confidence distributions across global solvers;
- create new biological fixtures or claim duplicate tasks are independent evidence;
- redesign the reconstruction pipeline;
- publish local test or benchmark material to the reviewer-facing branch.
