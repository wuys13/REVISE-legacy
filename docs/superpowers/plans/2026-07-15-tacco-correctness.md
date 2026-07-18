# TACCO Correctness Repair Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking. Those sub-skills are not installed in this session, so execution uses the equivalent built-in multi-agent workflow: one bounded implementation owner per task, root-agent diff review, CFFF-only tests, and an independent final review.

**Goal:** Repair verified POT/TACCO correctness defects and produce a reproducible CFFF report comparing POT/POT, TACCO/POT, and TACCO/TACCO for all six benchmark task names.

**Architecture:** Keep the existing pipeline and runner structure. Add one shared graph similarity conversion, extend the existing local-OT wrapper with an explicit hard support mask, propagate that mask through graph aggregation, and align every posterior/coupling by semantic labels before conversion to NumPy. Benchmark routing remains config-driven; external ignored test and benchmark harnesses provide telemetry without adding a production instrumentation API.

**Tech Stack:** Python 3.11, NumPy, pandas, SciPy sparse, AnnData/Scanpy, POT 0.9.5, TACCO 0.5.0, pytest, Git worktrees, CFFF SSH execution.

---

## File map

Tracked source files to modify:

- `revise/backend/ops/distance.py`: graph similarity-to-distance conversion.
- `revise/backend/ops/local_ot.py`: support stabilization, hard-masked POT/TACCO solve, TACCO default-output validation.
- `revise/backend/kernels/graph_aggregate.py`: mask-aware aggregation and identity fallback.
- `revise/config/runner_conf.py`: benchmark `rec_ot_method` fields.
- `revise/backend/adapters.py`: translate `local_ot.method` into all benchmark runner contracts.
- `revise/backend/runners/sp_svc_benchmark.py`: positive-edge top-k, distance semantics, native solver routing, exact fallback.
- `revise/backend/runners/sp_svc_application.py`: positive-edge top-k, distance semantics, mask propagation.
- `revise/backend/runners/sc_svc_sr_benchmark.py`: shared correct distance, hard mask, native solver routing, labeled allocation.
- `revise/backend/runners/sc_svc_sr_application.py`: shared distance, hard mask, labeled allocation.
- `revise/backend/runners/sc_svc_impute_benchmark.py`: native solver routing and subcluster-label alignment.
- `revise/backend/ops/posterior_conditioning.py`: labeled SR posterior/reference alignment.
- `revise/backend/kernels/global_anchoring.py`: exact TACCO result-key and posterior contract.
- `revise/recon/pipeline.py`: ground-truth/prediction metric argument order.

Local-only, ignored verification files to create and never stage:

- `tests/local_validation/test_local_ot_contract.py`
- `tests/local_validation/test_graph_ot_paths.py`
- `tests/local_validation/test_label_alignment.py`
- `tests/local_validation/test_global_tacco_and_metrics.py`
- `tests/local_validation/test_aggregate_tacco_correctness.py`
- `tools/local_validation/derive_tacco_raw_reference.py`
- `tools/local_validation/run_tacco_correctness_matrix.py`
- `tools/local_validation/aggregate_tacco_correctness.py`

CFFF paths:

```bash
NEW_ROOT=/cpfs01/projects-HDD/cfff-a2c078b2901c_HDD/jiaoyifeng/code/revise_tacco_correctness_20260715
PY=/cpfs01/projects-HDD/cfff-a2c078b2901c_HDD/jiaoyifeng/code/revise_sl_validation_20260714/venv/bin/python
FROZEN=/cpfs01/projects-HDD/cfff-a2c078b2901c_HDD/jiaoyifeng/code/revise_sl_ot_benchmark_compare_20260714
```

## Task 1: Add the local-OT support and graph-distance contracts

**Files:**

- Modify: `revise/backend/ops/local_ot.py`
- Modify: `revise/backend/ops/distance.py`
- Test: `tests/local_validation/test_local_ot_contract.py` (ignored)

- [ ] **Step 1: Write failing distance and support tests**

Create the ignored test file with concrete direction, cascade-pruning, default-TACCO signature, hard-mask, and marginal-failure cases:

```python
import sys
import types
import warnings

import numpy as np
import pytest

from revise.backend.ops.distance import similarity_to_distance
from revise.backend.ops.local_ot import solve_local_ot, stabilize_local_ot_support


def test_similarity_to_distance_prefers_high_similarity():
    sim = np.array([[0.9, 0.1], [0.2, 0.8]])
    mask = np.ones_like(sim, dtype=bool)
    got = similarity_to_distance(sim, mask)
    expected = np.array([[0.0, 8.0 / 9.0], [7.0 / 9.0, 1.0 / 9.0]])
    np.testing.assert_allclose(got, expected)
    np.testing.assert_array_equal(np.argmin(got, axis=1), np.argmax(sim, axis=1))


def test_stabilize_support_prunes_cascade():
    source = np.array([1.0, 0.0])
    target = np.array([1.0, 1.0])
    support = np.array([[True, False], [False, True]])
    source_idx, target_idx, active = stabilize_local_ot_support(source, target, support)
    np.testing.assert_array_equal(source_idx, [0])
    np.testing.assert_array_equal(target_idx, [0])
    np.testing.assert_array_equal(active, [[True]])


def test_tacco_uses_defaults_and_hard_mask(monkeypatch):
    calls = []

    def fake_solve(a, b, cost):
        calls.append((a.copy(), b.copy(), cost.copy()))
        return np.array([[0.4, 0.3], [0.0, 0.3]])

    monkeypatch.setitem(sys.modules, "tacco", types.SimpleNamespace(
        utils=types.SimpleNamespace(solve_OT=fake_solve)
    ))
    support = np.array([[True, True], [False, True]])
    got = solve_local_ot(
        [0.7, 0.3], [0.4, 0.6], [[0.0, 0.2], [0.0, 0.0]],
        method="tacco", valid_support_mask=support,
    )
    assert len(calls) == 1
    assert np.isposinf(calls[0][2][1, 0])
    assert got[1, 0] == 0.0


def test_tacco_rejects_marginal_failure(monkeypatch):
    def bad_solve(a, b, cost):
        return np.array([[0.6, 0.0], [0.0, 0.4]])

    monkeypatch.setitem(sys.modules, "tacco", types.SimpleNamespace(
        utils=types.SimpleNamespace(solve_OT=bad_solve)
    ))
    with pytest.raises(ValueError, match="source marginal"):
        solve_local_ot(
            [0.3, 0.7], [0.6, 0.4], [[0.0, 0.2], [0.0, 0.0]],
            method="tacco",
            valid_support_mask=np.array([[True, True], [False, True]]),
        )


def test_tacco_numerical_warning_is_failure(monkeypatch):
    def warning_solve(a, b, cost):
        warnings.warn("Numerical errors at iteration 12", RuntimeWarning)
        return np.outer(a, b)

    monkeypatch.setitem(sys.modules, "tacco", types.SimpleNamespace(
        utils=types.SimpleNamespace(solve_OT=warning_solve)
    ))
    with pytest.raises(ValueError, match="Numerical errors"):
        solve_local_ot([1], [1], [[0]], method="tacco")


def test_real_default_tacco_prefers_low_distance_and_honors_mask():
    pytest.importorskip("tacco")
    sim = np.array([[0.95, 0.05], [0.05, 0.95]])
    support = np.ones_like(sim, dtype=bool)
    distance = similarity_to_distance(sim, support)
    coupling = solve_local_ot(
        [0.5, 0.5], [0.5, 0.5], distance,
        method="tacco", valid_support_mask=support,
    )
    assert np.trace(coupling) > 0.999
    assert coupling[0, 1] + coupling[1, 0] < 1e-12

    nested_support = np.array([[True, True], [False, True]])
    masked = solve_local_ot(
        [0.7, 0.3], [0.4, 0.6], [[0.0, 0.2], [0.0, 0.0]],
        method="tacco", valid_support_mask=nested_support,
    )
    assert masked[1, 0] == 0.0
    assert abs(masked.sum() - 1.0) <= 1e-6
```

- [ ] **Step 2: Run the focused file on the untouched base in CFFF**

Bundle the committed branch, upload the ignored test separately, and run:

```bash
export PYTHONPATH=$NEW_ROOT/source
$PY -m pytest -q $NEW_ROOT/tests_hidden/test_local_ot_contract.py
```

Expected: failures because `similarity_to_distance`, `stabilize_local_ot_support`, and `valid_support_mask` do not exist.

- [ ] **Step 3: Implement `similarity_to_distance`**

Add this complete public helper to `revise/backend/ops/distance.py`:

```python
def similarity_to_distance(similarity, valid_neighbor_mask):
    similarity = np.asarray(similarity, dtype=np.float64)
    valid = np.asarray(valid_neighbor_mask, dtype=bool)
    if similarity.ndim != 2:
        raise ValueError(f"similarity must be 2D, got shape={similarity.shape}")
    if valid.shape != similarity.shape:
        raise ValueError(
            f"valid_neighbor_mask shape {valid.shape} != similarity shape {similarity.shape}"
        )
    distance = np.full(similarity.shape, np.inf, dtype=np.float64)
    if not np.any(valid):
        return distance
    values = similarity[valid]
    if not np.all(np.isfinite(values)):
        raise ValueError("valid similarities must be finite")
    if np.any(values <= 0):
        raise ValueError("valid similarities must be strictly positive")
    maximum = float(values.max())
    distance[valid] = np.clip(1.0 - values / maximum, 0.0, 1.0)
    return distance
```

- [ ] **Step 4: Implement stabilized support and masked solve**

Extend `solve_local_ot` with `valid_support_mask=None`. Preserve current POT mass units; normalize only the active TACCO marginals. Use these exact validation rules:

First split the current input validation so it does not reject the positive infinity used outside support. Marginals must remain finite and nonnegative; cost must have the correct shape and may not contain NaN or negative infinity. Finiteness/nonnegativity of supported cost entries is checked only after the mask is known:

```python
def _validated_inputs(source_mass, target_mass, cost_matrix):
    source = np.asarray(source_mass).ravel()
    target = np.asarray(target_mass).ravel()
    cost = np.asarray(cost_matrix)
    if cost.shape != (source.size, target.size):
        raise ValueError(
            "Local OT cost shape must equal (source size, target size): "
            f"{cost.shape} vs {(source.size, target.size)}"
        )
    for name, values in (("source mass", source), ("target mass", target)):
        if not np.all(np.isfinite(values)):
            raise ValueError(f"Local OT {name} must contain only finite values")
    if np.isnan(cost).any() or np.isneginf(cost).any():
        raise ValueError("Local OT cost must not contain NaN or negative infinity")
    if np.any(source < 0) or np.any(target < 0):
        raise ValueError("Local OT marginals must be non-negative")
    if float(source.sum()) <= 0 or float(target.sum()) <= 0:
        raise ValueError("Local OT marginals must each have positive total mass")
    return source, target, cost
```

```python
def stabilize_local_ot_support(source_mass, target_mass, valid_support_mask):
    source = np.asarray(source_mass).ravel()
    target = np.asarray(target_mass).ravel()
    support = np.asarray(valid_support_mask, dtype=bool)
    if support.shape != (source.size, target.size):
        raise ValueError(
            f"valid_support_mask shape {support.shape} != {(source.size, target.size)}"
        )
    source_active = source > 0
    target_active = target > 0
    while True:
        current = support & source_active[:, None] & target_active[None, :]
        next_source = source_active & current.any(axis=1)
        next_target = target_active & current.any(axis=0)
        if np.array_equal(next_source, source_active) and np.array_equal(next_target, target_active):
            break
        source_active = next_source
        target_active = next_target
    source_idx = np.flatnonzero(source_active)
    target_idx = np.flatnonzero(target_active)
    return source_idx, target_idx, support[np.ix_(source_idx, target_idx)]
```

Inside `solve_local_ot`:

```python
full_shape = cost.shape
normalized_method = str(method).strip().lower()
if normalized_method not in {"pot", "tacco"}:
    raise ValueError(
        f"Unsupported local OT method {method!r}; expected one of ['pot', 'tacco']"
    )
if normalized_method == "pot" and (pot_reg is None or pot_reg_m is None):
    raise ValueError("POT local OT requires pot_reg and pot_reg_m")
if normalized_method == "tacco" and reference_measure is not None:
    raise ValueError(
        "TACCO local OT does not support posterior reference-measure conditioning"
    )
if reference_measure is not None and np.asarray(reference_measure).shape != full_shape:
    raise ValueError(
        f"Local OT reference measure has shape {np.asarray(reference_measure).shape}, "
        f"expected {full_shape}"
    )

if valid_support_mask is None:
    support = np.ones(full_shape, dtype=bool)
    source_idx = np.arange(source.size)
    target_idx = np.arange(target.size)
else:
    support = np.asarray(valid_support_mask, dtype=bool)
    source_idx, target_idx, active_support = stabilize_local_ot_support(source, target, support)
    if source_idx.size == 0 or target_idx.size == 0:
        return np.zeros(full_shape, dtype=np.float64)

active_source = source[source_idx]
active_target = target[target_idx]
active_cost = cost[np.ix_(source_idx, target_idx)].astype(np.float64, copy=True)
active_support = support[np.ix_(source_idx, target_idx)]
if not np.all(np.isfinite(active_cost[active_support])):
    raise ValueError("valid local OT costs must be finite")
if np.any(active_cost[active_support] < 0):
    raise ValueError("valid local OT costs must be non-negative")
active_cost[~active_support] = np.inf
```

Method, required POT parameters, full-shape reference measure, and TACCO/reference incompatibility are therefore validated before an empty-support return. Invalid configuration must never be hidden by an all-zero coupling fallback.

After solver return, check shape/finite/nonnegative, invalid mass `<=1e-12`, and expand back to `full_shape`. In the TACCO branch additionally check:

```python
source_norm = active_source / active_source.sum()
target_norm = active_target / active_target.sum()
total_error = abs(float(active_coupling.sum()) - 1.0)
source_error = np.abs(active_coupling.sum(axis=1) - source_norm)
target_error = np.abs(active_coupling.sum(axis=0) - target_norm)
if total_error > 1e-6:
    raise ValueError(f"TACCO coupling total-mass error {total_error:.6g} > 1e-6")
if source_error.sum() > 1e-2 or source_error.max(initial=0.0) > 5e-3:
    raise ValueError(
        "TACCO source marginal validation failed: "
        f"l1={source_error.sum():.6g}, max_abs={source_error.max():.6g}, "
        f"support_edges={int(active_support.sum())}/{active_support.size}"
    )
if target_error.sum() > 1e-6 or target_error.max(initial=0.0) > 1e-6:
    raise ValueError(
        "TACCO target marginal validation failed: "
        f"l1={target_error.sum():.6g}, max_abs={target_error.max():.6g}, "
        f"support_edges={int(active_support.sum())}/{active_support.size}"
    )
```

Capture warnings around the unparameterized call `tacco.utils.solve_OT(source_norm, target_norm, active_cost)` and fail if any warning contains `Numerical errors at iteration`.

If `reference_measure` is present, validate it against the original full cost shape, slice it with the same `source_idx`/`target_idx`, and pass only the active slice to POT. Do not pass it to TACCO and do not silently reshape it:

```python
reference_active = None
if reference_measure is not None:
    reference = np.asarray(reference_measure)
    if reference.shape != full_shape:
        raise ValueError(
            f"Local OT reference measure has shape {reference.shape}, expected {full_shape}"
        )
    reference_active = reference[np.ix_(source_idx, target_idx)]
```

- [ ] **Step 5: Run the contract tests in CFFF**

```bash
export PYTHONPATH=$NEW_ROOT/source
$PY -m pytest -q $NEW_ROOT/tests_hidden/test_local_ot_contract.py
```

Expected: all tests pass; the spy records exactly three positional TACCO arguments and no tuning keyword arguments, and the real installed TACCO 0.5.0 test places essentially all mass on the high-similarity diagonal while assigning exactly zero mass outside hard support.

- [ ] **Step 6: Commit the tracked core helpers only**

```bash
git add revise/backend/ops/distance.py revise/backend/ops/local_ot.py
git commit -m "fix local OT support contract"
```

Do not add `tests/`.

## Task 2: Make graph aggregation mask-aware

**Files:**

- Modify: `revise/backend/kernels/graph_aggregate.py`
- Test: `tests/local_validation/test_graph_ot_paths.py` (ignored)

- [ ] **Step 1: Write failing dense and CSR fallback tests**

```python
from types import SimpleNamespace

import anndata as ad
import numpy as np
import pytest
from scipy import sparse

from revise.backend.kernels.graph_aggregate import GraphAggregateKernel


@pytest.mark.parametrize("as_sparse", [False, True])
def test_zero_valid_coupling_preserves_expression(as_sparse):
    raw = np.array([[1.0, 2.0], [1000.0, 2000.0]])
    X = sparse.csr_matrix(raw) if as_sparse else raw.copy()
    adata = ad.AnnData(X)
    kernel = GraphAggregateKernel(SimpleNamespace(rec_alpha=1.0), None)
    got = kernel.run(
        adata,
        neighbor_idx_matrix=np.array([[1, 0], [0, 1]]),
        coupling_matrix=np.zeros((2, 2)),
        valid_neighbor_mask=np.array([[True, False], [False, False]]),
    )
    result = got.X.toarray() if sparse.issparse(got.X) else np.asarray(got.X)
    np.testing.assert_array_equal(result, raw)


def test_invalid_slot_mass_is_rejected():
    adata = ad.AnnData(np.eye(2))
    kernel = GraphAggregateKernel(SimpleNamespace(rec_alpha=1.0), None)
    with pytest.raises(ValueError, match="invalid neighbor"):
        kernel.run(
            adata,
            np.array([[0, 1], [1, 0]]),
            np.array([[1.0, 0.0], [1e-6, 1.0]]),
            valid_neighbor_mask=np.array([[True, False], [True, True]]),
        )
```

- [ ] **Step 2: Run the tests in CFFF and confirm the old uniform fallback fails**

Expected: `TypeError` for the new mask argument and/or expression differs from raw.

- [ ] **Step 3: Implement the compatible mask argument and identity fallback**

Use this signature:

```python
def run(
    self,
    adata: AnnData,
    neighbor_idx_matrix,
    coupling_matrix,
    alpha_override=None,
    valid_neighbor_mask=None,
):
```

Keep `alpha_override` as the fourth positional argument for backward compatibility. New callers pass `valid_neighbor_mask` by keyword.

Validate `(n_obs, K)`, `(K, n_obs)`, and `(n_obs, K)`. Treat `None` as all true. Reject nonfinite or negative coupling. Assert total absolute invalid-slot mass `<=1e-12`, zero it, and build `W` only from valid data. Replace the uniform padded-neighbor backup with:

```python
zero_rows = np.flatnonzero(row_sums == 0)
if zero_rows.size:
    W = W.tolil()
    W[zero_rows, zero_rows] = 1.0
    W = W.tocsr()
    row_sums = np.asarray(W.sum(axis=1)).ravel()
```

This makes `W @ X == X` for fallback rows even when `rec_alpha == 1`.

- [ ] **Step 4: Run the focused graph aggregation tests in CFFF**

Expected: dense and CSR cases pass; `1e-6` invalid mass fails; add a `1e-13` case and confirm it is zeroed.

- [ ] **Step 5: Commit**

```bash
git add revise/backend/kernels/graph_aggregate.py
git commit -m "fix masked graph aggregation"
```

## Task 3: Correct graph top-k, costs, and solver calls

**Files:**

- Modify: `revise/config/runner_conf.py`
- Modify: `revise/backend/adapters.py`
- Modify: `revise/backend/runners/sp_svc_benchmark.py`
- Modify: `revise/backend/runners/sp_svc_application.py`
- Modify: `revise/backend/runners/sc_svc_sr_benchmark.py`
- Modify: `revise/backend/runners/sc_svc_sr_application.py`
- Test: `tests/local_validation/test_graph_ot_paths.py` (ignored)

- [ ] **Step 1: Add failing top-k and orientation tests**

Add a test for `_compute_topk_expression` where a row has one positive edge and `K=3`. Assert it returns exactly one true slot, accumulates only that donor into `nu`, and leaves the two padded slots false. Add solver spies for each runner that assert:

```python
assert cost.shape == support.shape == (K, n_target)
assert graph_mask.shape == (n_target, K)
assert np.all(cost[support] >= 0)
assert np.all(np.isposinf(cost[~support]))
```

For high-diagonal similarity, assert the finite valid diagonal cost is lower than the off-diagonal cost.

Add an all-valid SR golden test that proves the shared helper does not introduce the rejected second normalization:

```python
import ot


def test_all_valid_sr_pot_matches_existing_distance_scale():
    sim = np.array([[0.9, 0.3], [0.2, 0.8]])
    mask = np.ones_like(sim, dtype=bool)
    old_distance = 1.0 - sim / sim.max()
    new_distance = similarity_to_distance(sim, mask)
    np.testing.assert_allclose(new_distance, old_distance)
    nu = np.array([2.0, 1.0])
    mu = np.array([1.5, 1.5])
    direct = ot.unbalanced.sinkhorn_unbalanced(
        nu, mu, old_distance.T, reg=0.05, reg_m=1.0,
        reg_type="kl", numItermax=5000,
    )
    wrapped = solve_local_ot(
        nu, mu, new_distance.T, method="pot",
        pot_reg=0.05, pot_reg_m=1.0, pot_reg_type="kl",
        valid_support_mask=mask.T,
    )
    np.testing.assert_allclose(wrapped, direct, rtol=1e-10, atol=1e-12)
```

- [ ] **Step 2: Run these tests against the old code in CFFF**

Expected: sp application includes padded zero edges, benchmark calls POT directly, and application/SR application prefer low-similarity edges.

- [ ] **Step 3: Add benchmark solver fields before changing benchmark runners**

Add to `BenchmarkSegConf`, `BenchmarkSrConf`, and `BenchmarkImputeConf`:

```python
rec_ot_method: str = "pot"
```

Add to each corresponding adapter constructor:

```python
rec_ot_method=str(_cfg_get(cfg, "local_ot", "method", default="pot")),
```

This prerequisite prevents the graph benchmark runners from referencing a field their configuration contracts do not yet expose. Do not change router `ot_solver`; it is only a no-op provenance plugin.

- [ ] **Step 4: Fix sp-SVC application top-k**

Change `_dense_stable_topk` to select only `row > 0`. Change `_compute_topk_expression` to return:

```python
(
    similarity_matrix,
    neighbor_margin_expr,
    neighbor_idx_matrix,
    valid_neighbor_mask,
    dense_fallback_rows,
)
```

For each row use `take = len(idx)`, assign only `:take`, set `valid_neighbor_mask[i, :take] = True`, and accumulate `neighbor_margin_expr[:take]` only.

- [ ] **Step 5: Replace sp application cost construction**

```python
source_idx, target_idx, active_support = stabilize_local_ot_support(
    nu, mu, valid_neighbor_mask.T
)
stable_support = np.zeros(valid_neighbor_mask.T.shape, dtype=bool)
stable_support[np.ix_(source_idx, target_idx)] = active_support
valid_neighbor_mask = stable_support.T
distance_matrix = similarity_to_distance(similarity_matrix, valid_neighbor_mask)
if posterior_affinity is not None and posterior_conditioning_enabled(self.config, "cost"):
    distance_matrix = condition_cost_matrix(
        distance_matrix,
        posterior_affinity,
        self.config.posterior_conditioning_cost_strength,
    )
distance_matrix[~valid_neighbor_mask] = np.inf
coupling = solve_local_ot(
    nu,
    mu,
    distance_matrix.T,
    method=self.config.rec_ot_method,
    pot_reg=self.config.rec_pot_reg,
    pot_reg_m=self.config.rec_pot_reg_m,
    pot_reg_type=self.config.rec_pot_reg_type,
    pot_verbose=True,
    pot_num_iter_max=5000,
    reference_measure=reference_measure,
    valid_support_mask=valid_neighbor_mask.T,
)
```

Pass `valid_neighbor_mask` to `GraphAggregateKernel.run`. Delete `1/(1-similarity)` and the second cost normalization.

- [ ] **Step 6: Apply the same graph contract to the other three paths**

In sp benchmark, select only positive cross-graph edges, stabilize support before computing the active similarity maximum, route through `solve_local_ot`, and preserve the base row whenever valid coupling sum is zero. In SR application and SR benchmark, create `valid_neighbor_mask` while filling top-k slots, stabilize it against `nu` and `mu`, call `similarity_to_distance`, restore `np.inf` after optional cost conditioning, pass `valid_neighbor_mask.T` to the solver and the untransposed mask to graph aggregation.

Do not alter SR benchmark's existing selective-target participation semantics in this task; only its final write-back remains selective. Do not apply graph distance or support masking to gene-impute OT.

- [ ] **Step 7: Run focused path tests in CFFF**

Expected: all four graph paths use `(K, n_target)` hard support, invalid donors never enter expression aggregation, and zero-valid coupling preserves raw expression.

- [ ] **Step 8: Commit**

```bash
git add revise/config/runner_conf.py revise/backend/adapters.py \
  revise/backend/runners/sp_svc_benchmark.py \
  revise/backend/runners/sp_svc_application.py \
  revise/backend/runners/sc_svc_sr_benchmark.py \
  revise/backend/runners/sc_svc_sr_application.py
git commit -m "fix graph OT distance and padding"
```

## Task 4: Route impute benchmark local OT natively

**Files:**

- Modify: `revise/backend/runners/sc_svc_impute_benchmark.py`
- Test: `tests/local_validation/test_graph_ot_paths.py` (ignored)
- Test: `tests/local_validation/test_label_alignment.py` (ignored)

- [ ] **Step 1: Write failing routing tests**

Assert the three dataclasses and adapters changed in Task 3 expose `rec_ot_method="tacco"`. Spy on the impute runner and assert the configured method reaches `solve_local_ot` while the spot-by-subcluster cost orientation remains unchanged.

- [ ] **Step 2: Run on CFFF and confirm benchmark fields/calls are absent**

Expected: dataclass/adapter checks pass because Task 3 established the contracts, but the impute runner spy still captures its hard-coded POT call.

- [ ] **Step 3: Route impute through the existing wrapper**

Replace the hard-coded impute Sinkhorn call with:

```python
T_values = solve_local_ot(
    spot_prior.values,
    type_prior.values,
    ot_cost / dist_max,
    method=self.config.rec_ot_method,
    pot_reg=self.config.rec_impute_pot_reg,
    pot_reg_m=self.config.rec_impute_pot_reg_m,
    pot_reg_type=self.config.rec_impute_pot_reg_type,
    pot_verbose=True,
    pot_num_iter_max=5000,
    reference_measure=sinkhorn_kwargs.get("c"),
)
T_matrix = pd.DataFrame(T_values, index=spot_prior.index, columns=type_prior.index)
```

TACCO receives no POT arguments internally because `solve_local_ot` ignores them in the TACCO branch. Posterior `reference` mode must continue to raise for TACCO; benchmark mode remains `cost`.

- [ ] **Step 4: Run routing tests and a six-route dry manifest in CFFF**

Expected: all six task routes resolve `rec_ot_method=tacco` when requested and no local call is recorded as POT.

- [ ] **Step 5: Commit**

```bash
git add revise/backend/runners/sc_svc_impute_benchmark.py
git commit -m "route benchmark local OT method"
```

## Task 5: Align gene-impute and SR categories by label

**Files:**

- Modify: `revise/backend/runners/sc_svc_impute_benchmark.py`
- Modify: `revise/backend/ops/posterior_conditioning.py`
- Modify: `revise/backend/runners/sc_svc_sr_application.py`
- Modify: `revise/backend/runners/sc_svc_sr_benchmark.py`
- Test: `tests/local_validation/test_label_alignment.py` (ignored)

- [ ] **Step 1: Write failing reversed-label tests**

```python
import numpy as np
import pandas as pd
import pytest

from revise.backend.ops.posterior_conditioning import posterior_reference_allocation
from revise.backend.runners.sc_svc_impute_benchmark import _align_coupling_to_merged_subclusters


def test_sr_allocation_reorders_categories():
    posterior = pd.DataFrame([[0.0, 1.0]], columns=["B", "A"])
    profiles = pd.DataFrame([[10.0], [100.0]], index=["A", "B"])
    got = posterior_reference_allocation(np.array([[5.0]]), posterior, profiles)
    assert got.shape == (1, 1, 2)
    assert got[0, 0, 0] == pytest.approx(5.0)
    assert got[0, 0, 1] == pytest.approx(0.0)


def test_sr_allocation_rejects_unlabeled_posterior():
    profiles = pd.DataFrame([[1.0]], index=["A"])
    with pytest.raises(ValueError, match="DataFrame"):
        posterior_reference_allocation(np.ones((1, 1)), np.ones((1, 1)), profiles)
```

Add impute cases with merged labels `["B", "A"]` and coupling columns `["A", "B"]`, plus duplicate/missing/extra label failures.

- [ ] **Step 2: Run the tests in CFFF and confirm positional behavior fails**

- [ ] **Step 3: Add exact subcluster alignment**

Add a private helper to `sc_svc_impute_benchmark.py` that rejects null/duplicate/missing/extra labels, reindexes coupling columns to `merged_ref.obs[subcluster_key]`, then renames them to `merged_ref.obs_names`. Call it immediately after `merge_subcluster` and before `GeneImputeKernel.run`. Do not normalize `/` to `_` for subclusters; both labels originate from the same column and must match exactly.

- [ ] **Step 4: Make SR allocation labeled**

Change `posterior_reference_allocation` to require pandas DataFrames for posterior and reference profiles. Normalize both axes with `str(label).replace("/", "_")`; reject nulls, original duplicates, normalized collisions, and missing/extra categories; reindex posterior columns to reference row order; only then convert to NumPy and run the existing allocation math.

Update SR benchmark so `obsm["Level1"]` remains a DataFrame and `sc_ref_all` is passed as a DataFrame. In SR application, import the shared helper and replace the existing inline `cell_contributions[:, np.newaxis, :] * sc_ref_all.values.T` block in full:

```python
Y = posterior_reference_allocation(
    X,
    cell_contributions,
    sc_ref_all,
    beta=1.0,
)
```

Do not merely remove `.values`; pandas DataFrames do not support the existing three-dimensional NumPy indexing expression.

- [ ] **Step 5: Run alignment and runner-boundary tests in CFFF**

Expected: reversed categories map correctly, collisions fail, and both runners pass labeled objects into allocation.

- [ ] **Step 6: Commit**

```bash
git add revise/backend/runners/sc_svc_impute_benchmark.py \
  revise/backend/ops/posterior_conditioning.py \
  revise/backend/runners/sc_svc_sr_application.py \
  revise/backend/runners/sc_svc_sr_benchmark.py
git commit -m "fix OT category alignment"
```

## Task 6: Enforce the global TACCO result contract and metric semantics

**Files:**

- Modify: `revise/backend/kernels/global_anchoring.py`
- Modify: `revise/recon/pipeline.py`
- Test: `tests/local_validation/test_global_tacco_and_metrics.py` (ignored)

- [ ] **Step 1: Write failing stale-key and metric-order tests**

Use a fake `tacco.tl.annotate` that writes `obsm["Level1"]` with the correct posterior while the input already contains an opposite `obsm["PD_of_ST_unit"]`. Assert labels/confidence come from `Level1`, the result is reordered to ST obs order, unused reference categorical levels are ignored, and no TACCO tuning keyword is passed.

For metrics, spy on `compute_metric` in `UnifiedReconstructionPipeline.evaluate_if_needed` and assert its first AnnData argument is ground truth. Add a numeric test with different GT/pred means and assert NRMSE uses the GT mean.

- [ ] **Step 2: Run in CFFF and confirm stale key wins and metric arguments are reversed**

- [ ] **Step 3: Validate only the requested TACCO key**

In the TACCO branch read only:

```python
if self.cell_type_col not in st_adata_raw.obsm:
    raise KeyError(
        f"TACCO did not write requested obsm[{self.cell_type_col!r}]"
    )
cell_type_ot = self._validate_tacco_result(
    st_adata_raw.obsm[self.cell_type_col],
    st_adata.obs_names,
    sc_ref_adata.obs[self.cell_type_col],
)
st_adata.obsm = st_adata_raw.obsm.copy()
st_adata.obsm[self.cell_type_col] = cell_type_ot
return self._assign_result(cell_type_ot, st_adata)
```

The validator requires a DataFrame; validates unique/no-missing/no-extra obs before reindex; converts result/reference labels to strings; uses non-null first-observed reference labels and ignores unused categorical levels; rejects column collisions, missing/extra categories, nonfinite/negative values, and zero-mass rows.

- [ ] **Step 4: Correct metric argument order**

Change exactly:

```python
metrics_df = compute_metric(
    gt, pred, ctx.logger, adata_process=False, gene_list=None, normalize=True
)
```

- [ ] **Step 5: Run focused CFFF tests**

Expected: stale `PD_of_ST_unit` cannot affect labels, TACCO spy sees only AnnData/annotation key/result key, and NRMSE matches the ground-truth denominator.

- [ ] **Step 6: Commit**

```bash
git add revise/backend/kernels/global_anchoring.py revise/recon/pipeline.py
git commit -m "fix TACCO result and metric contracts"
```

## Task 7: Run the complete focused and functional suite on CFFF

**Files:**

- Use: all ignored tests above
- Use: external validators copied from the frozen CFFF validation workspace

- [ ] **Step 1: Create a clean remote source from the branch bundle**

Create a Git bundle and one archive of ignored focused tests after all tracked commits:

```bash
git bundle create /tmp/revise_tacco_fix.bundle codex/fix-tacco-integration
tar -czf /tmp/revise_tacco_tests.tgz tests/local_validation
/Users/jiaoyifeng/PycharmProjects/gpu-monitor/.venv/bin/python \
  /tmp/cfff_exec.py --port 30162 --timeout 120 \
  --upload /tmp/revise_tacco_fix.bundle /tmp/revise_tacco_fix.bundle
/Users/jiaoyifeng/PycharmProjects/gpu-monitor/.venv/bin/python \
  /tmp/cfff_exec.py --port 30162 --timeout 120 \
  --upload /tmp/revise_tacco_tests.tgz /tmp/revise_tacco_tests.tgz
```

Then run remotely:

```bash
mkdir -p $NEW_ROOT
rm -rf $NEW_ROOT/source
git clone -b codex/fix-tacco-integration /tmp/revise_tacco_fix.bundle $NEW_ROOT/source
tar -xzf /tmp/revise_tacco_tests.tgz -C $NEW_ROOT
rm -rf $NEW_ROOT/tests_hidden
mv $NEW_ROOT/tests/local_validation $NEW_ROOT/tests_hidden
mkdir -p $NEW_ROOT/source/tools/local_validation
cp $FROZEN/experiment_source/tools/local_validation/validate_refactor.py \
  $NEW_ROOT/source/tools/local_validation/validate_refactor.py
export PYTHONPATH=$NEW_ROOT/source
export OMP_NUM_THREADS=8 MKL_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 NUMBA_NUM_THREADS=8
export MPLBACKEND=Agg
```

- [ ] **Step 2: Run all hidden focused tests**

```bash
$PY -m pytest -q $NEW_ROOT/tests_hidden
```

Expected: all focused tests pass. Record test count, elapsed time, warnings, and skipped tests.

- [ ] **Step 3: Run structural routing validation**

Run the copied external validator from its expected `source/tools/local_validation` location so its repository-root discovery resolves to `$NEW_ROOT/source`:

```bash
cd $NEW_ROOT/source
$PY tools/local_validation/validate_refactor.py
```

Expected: all routes/configs validate, including six TACCO local routes.

- [ ] **Step 4: Run six small real-data strategy smokes**

Run sp benchmark, SR benchmark, and impute benchmark once with POT local and once with TACCO local using a bounded sample. Require valid H5AD output, expected dimensions, finite metrics, correct actual solver, and no TACCO marginal-validation failure.

- [ ] **Step 5: Record legacy-suite differences separately**

If copied historical tests fail because they target files removed by `a8b9be0`, report them as legacy mismatch. They do not replace the focused suite, structural validation, strategy smokes, or full matrix.

## Task 8: Build and validate the derived raw reference on CFFF

**Files:**

- Create: `tools/local_validation/derive_tacco_raw_reference.py` (ignored)
- Output: `$NEW_ROOT/derived_fixtures/real_sc_ref_raw.h5ad`
- Output: `$NEW_ROOT/derived_fixtures/manifest.json`

- [ ] **Step 1: Implement sparse-safe inversion**

The script must copy the log-reference matrix to CSR and operate only on nonzero data:

```python
X = source.X.tocsr().astype(np.float64, copy=True)
rows = np.repeat(np.arange(source.n_obs), np.diff(X.indptr))
restored = np.expm1(X.data) * (source.obs["nCount_RNA"].to_numpy()[rows] / 10000.0)
integer_residual = float(np.max(np.abs(restored - np.rint(restored))))
X.data = np.rint(restored)
X.eliminate_zeros()
derived = source.copy()
derived.X = X
```

Require unique obs/var names. Compute sparse row sums and validate maximum error against `nCount_RNA <=1e-8`. Align the existing raw reference by 24,620 shared observation names and all 18,071 gene names, then require `(derived_shared.X - raw_shared.X).nnz == 0`.

- [ ] **Step 2: Run derivation once and freeze its manifest**

Upload the ignored script and execute it with the exact verified sources:

```bash
/Users/jiaoyifeng/PycharmProjects/gpu-monitor/.venv/bin/python \
  /tmp/cfff_exec.py --port 30162 --timeout 120 \
  --upload tools/local_validation/derive_tacco_raw_reference.py \
  /tmp/derive_tacco_raw_reference.py

$PY /tmp/derive_tacco_raw_reference.py \
  --log-reference $FROZEN/full_raw_data/Sim2Real-ST/segmentation/P2CRC/cut_part1/real_sc_ref.h5ad \
  --raw-crosscheck $FROZEN/full_raw_data/Sim2Real-ST/batch_effect/P2CRC/cut_part1/real_sc_ref_all.h5ad \
  --output $NEW_ROOT/derived_fixtures/real_sc_ref_raw.h5ad \
  --manifest $NEW_ROOT/derived_fixtures/manifest.json
```

Expected invariants:

```text
shape = 24630 x 18071
nnz = 25120983
max integer residual = 1.8189894035458565e-12
max row-sum error <= 1e-8
shared sparse difference nnz = 0
```

- [ ] **Step 3: Link without overwriting originals**

Create a task-local data tree made of links to the frozen inputs, then add the derived reference under the two case roots:

```bash
rm -rf $NEW_ROOT/full_raw_data
cp -as $FROZEN/full_raw_data $NEW_ROOT/full_raw_data
ln -s $NEW_ROOT/derived_fixtures/real_sc_ref_raw.h5ad \
  $NEW_ROOT/full_raw_data/Sim2Real-ST/segmentation/P2CRC/cut_part1/real_sc_ref_raw.h5ad
ln -s $NEW_ROOT/derived_fixtures/real_sc_ref_raw.h5ad \
  $NEW_ROOT/full_raw_data/Sim2Real-ST/bin2cell/P2CRC/cut_part1/real_sc_ref_raw.h5ad
```

Record source/derived SHA256 and link targets in the manifest. Never replace `real_sc_ref.h5ad`.

## Task 9: Execute the 18-case benchmark matrix

**Files:**

- Create: `tools/local_validation/run_tacco_correctness_matrix.py` (ignored)
- Create: `tools/local_validation/aggregate_tacco_correctness.py` (ignored)
- Output: `$NEW_ROOT/runs/`
- Output: `$NEW_ROOT/report/`

- [ ] **Step 1: Encode the six cases directly in the external harness**

Do not import the removed `tools.local_validation` package. Define:

```python
CASES = {
    "segmentation": {"profile": "benchmark_seg", "seg_method": "seg_1", "sc_ref_file": "real_sc_ref_raw.h5ad"},
    "bin2cell": {"profile": "benchmark_bin2cell", "seg_method": "bin2cell", "sc_ref_file": "real_sc_ref_raw.h5ad"},
    "batch_effect": {"profile": "benchmark_sr_batch", "spot_size": 50, "sc_ref_file": "real_sc_ref_all.h5ad"},
    "spot_size": {"profile": "benchmark_sr_spot_size", "spot_size": 50, "sc_ref_file": "real_sc_ref_all.h5ad"},
    "gene_panel": {"profile": "benchmark_impute_panel", "sc_ref_file": "real_sc_ref.h5ad"},
    "gene_dropout": {"profile": "benchmark_impute_dropout", "sc_ref_file": "real_sc_ref.h5ad"},
}
REGIMES = {
    "pot_pot": ("pot", "pot"),
    "tacco_pot": ("tacco", "pot"),
    "tacco_tacco": ("tacco", "tacco"),
}
```

Every merged config must assert `posterior_conditioning.enabled is True` and `posterior_conditioning.mode == "cost"`.

- [ ] **Step 2: Instrument actual calls outside production code**

Instrument global and local boundaries separately. Wrap `GlobalAnchoringKernel.run` (and inspect its configured mode) for exactly one global call. Wrap the `solve_local_ot` binding used by each of the three benchmark runner modules and record its explicit `method` argument for local calls. Do not count raw `ot.unbalanced.sinkhorn_unbalanced` or `tc.utils.solve_OT` process-wide because global anchoring may call those internally and would contaminate local telemetry. Record requested/actual methods, call counts, finite valid-cost range, hard-mask size, invalid mass, fallback counts, elapsed time, and traceback. Reject a TACCO-local case if any runner-local call uses POT.

- [ ] **Step 3: Run the matrix**

Upload both completed ignored harnesses before invoking them:

```bash
/Users/jiaoyifeng/PycharmProjects/gpu-monitor/.venv/bin/python \
  /tmp/cfff_exec.py --port 30162 --timeout 120 \
  --upload tools/local_validation/run_tacco_correctness_matrix.py \
  /cpfs01/projects-HDD/cfff-a2c078b2901c_HDD/jiaoyifeng/code/revise_tacco_correctness_20260715/run_tacco_correctness_matrix.py
/Users/jiaoyifeng/PycharmProjects/gpu-monitor/.venv/bin/python \
  /tmp/cfff_exec.py --port 30162 --timeout 120 \
  --upload tools/local_validation/aggregate_tacco_correctness.py \
  /cpfs01/projects-HDD/cfff-a2c078b2901c_HDD/jiaoyifeng/code/revise_tacco_correctness_20260715/aggregate_tacco_correctness.py
```

Then execute remotely:

```bash
export PYTHONPATH=$NEW_ROOT/source
export REVISE_GENE_COMPARE_CACHE=$FROZEN/gene_preprocessing_cache/part1/compare_in_vs_all_panel_moranI.csv
$PY $NEW_ROOT/run_tacco_correctness_matrix.py --root $NEW_ROOT --python $PY
```

The harness records SHA256 for the compare CSV plus the sibling `adata_sc_in_panel.h5ad` and `adata_sc_all_panel.h5ad`, and asserts gene_panel/gene_dropout use the same three frozen cache files. Expected: all 18 named outcome contracts complete: 17 cases return metric-success artifacts, while `bin2cell/TACCO-TACCO` returns nonzero with the exact `ValueError: TACCO hard-support balanced OT is infeasible` prefix. A transient platform failure is retried. Any other failure, or a bin2cell failure lacking the bound infeasibility evidence, remains unsuccessful.

- [ ] **Step 4: Aggregate every metric**

```bash
$PY $NEW_ROOT/aggregate_tacco_correctness.py --root $NEW_ROOT
```

Produce CSV, JSON, and Markdown with exactly 120 task/regime/output/metric accounting rows: 116 computed rows and four explicit N/A rows for `bin2cell/TACCO-TACCO`. For every task/regime/output:

- PCC, SSIM, MSE, NRMSE_GT means and finite-gene counts;
- absolute and percentage difference from POT/POT;
- observation/gene counts and global label accuracy when available;
- runtime, peak memory when available, solver calls, mask/fallback counts, and failures;
- input/output SHA256 and merged-config digest.

The aggregator accepts no generic failed case. It validates the unique bin2cell N/A against all of the following before removing it from the failure table:

- identity `full/bin2cell/tacco_tacco`, `ok=false`, `code_data_or_contract`, and the exact production error prefix;
- source provenance, canonical merged-config hash, paired non-solver config, fixture digest/signature, and derived fixture equality with bin2cell POT/POT and TACCO/POT;
- global TACCO success, 50-by-988 support telemetry with a 50-by-938 active block and 10,445 edges, cost conditioning, and the failed explicit TACCO local call with no reference measure;
- `$NEW_ROOT/diagnostics/pre_fix_bin2cell_46a9f34_v3/diagnostic_float64_reanalysis.json`, SHA256 `58fd492b80b3854409c426994cbb540f45083ec1c2bbde9bb3b4d695ba625b55`;
- `$NEW_ROOT/diagnostics/rank_prefix_bin2cell_20260715/diagnostic.json`, SHA256 `634ac34202b6bf7ccb83dcd873f201c1df5ae9e5be85d21b18ec0c41287ecdb0`.

Keep bin2cell POT/POT versus TACCO/POT global deltas. Mark all comparisons requiring bin2cell TACCO local output as N/A. Produce separate macro scopes: POT/POT and TACCO/POT over four independent fixtures, then TACCO/POT and TACCO/TACCO over the three fully observed local fixtures.

Before output comparison, require every task's three regimes to have self-consistent merged-config and fixture digests, equal fixture signatures, equal non-solver configuration, equal derived/cache inputs where applicable, and self-consistent gene-cache digests. For cross-regime artifact pairing, read observation and gene identifiers from each live hash-bound H5AD. Require unique identifiers, equal sorted observation sets, and equality between every output observation set and its ground-truth intersection, while reporting observation-order equality separately. Continue to require both live gene order and gene-set equality.

Align metric CSV vectors by unique `Gene` ID, so their row order may differ but their gene sets may not. Compute three independent pairwise finite-gene intersections: POT/POT versus TACCO/POT for the global delta, POT/POT versus TACCO/TACCO for the full delta, and TACCO/POT versus TACCO/TACCO for the local increment. Macro summaries must use the means from the corresponding pair rather than one three-regime intersection.

- [ ] **Step 5: Test the aggregator contracts on CFFF**

Upload the ignored test to the external test directory; it resolves the separately uploaded root-level aggregator through an explicit environment variable:

```bash
/Users/jiaoyifeng/PycharmProjects/gpu-monitor/.venv/bin/python \
  /tmp/cfff_exec.py --port 30162 --timeout 120 \
  'mkdir -p /cpfs01/projects-HDD/cfff-a2c078b2901c_HDD/jiaoyifeng/code/revise_tacco_correctness_20260715/tests_hidden'
/Users/jiaoyifeng/PycharmProjects/gpu-monitor/.venv/bin/python \
  /tmp/cfff_exec.py --port 30162 --timeout 120 \
  --upload tests/local_validation/test_aggregate_tacco_correctness.py \
  /cpfs01/projects-HDD/cfff-a2c078b2901c_HDD/jiaoyifeng/code/revise_tacco_correctness_20260715/tests_hidden/test_aggregate_tacco_correctness.py
```

```bash
export PYTHONPATH=$NEW_ROOT/source
export REVISE_TACCO_AGGREGATOR_PATH=$NEW_ROOT/aggregate_tacco_correctness.py
$PY -m pytest -q $NEW_ROOT/tests_hidden/test_aggregate_tacco_correctness.py
```

Require fail-closed tests for case/error/evidence mutations, non-bin2cell fixture/config mismatches across regimes, exactly 120 accounting rows with four N/A rows, retained bin2cell global deltas with local deltas N/A, pair-specific finite masks, four-versus-three fixture macro counts, and live H5AD observation-set pairing with reordered observations.

- [ ] **Step 6: Mark duplicate evidence explicitly**

Verify and report that `batch_effect:50_3 == spot_size:50` and `gene_panel == gene_dropout` by fixture hashes, output hashes, and an algorithm-config digest that removes only `io.data_root`, `io.output_root`, `runtime.cf_strategy`, and `runtime.confounding` before canonical JSON hashing. Do not claim the raw merged-config hashes are equal because their task identities differ. Display all six task names, but compute aggregate scientific conclusions over the four independent fixtures only.

## Task 10: Review, repair, rerun, and hand off

**Files:**

- Review: every tracked diff from `origin/sl`
- Review: `$NEW_ROOT/report/tacco_correctness_report.md`

- [ ] **Step 1: Run static checks on the final tracked source in CFFF**

```bash
cd $NEW_ROOT/source
$PY -m compileall -q revise
$PY -m ruff check revise/backend revise/config revise/recon
```

Expected: zero syntax or lint errors in changed files. If repository-wide legacy lint fails, rerun on the exact changed file list and report both results.

- [ ] **Step 2: Request independent code review**

Use the available `requesting-code-review` skill. Review for spec compliance, matrix orientation, mask semantics, TACCO defaults, POT compatibility, label alignment, sparse safety, and unrelated changes.

- [ ] **Step 3: Fix every confirmed review finding and rerun affected CFFF tests**

No local runtime test substitutes for a CFFF rerun. Commit each coherent repair with a concise subject.

- [ ] **Step 4: Re-run the full acceptance gate**

Require focused tests, structural validation, six strategy smokes, 18/18 outcome contracts (17 metric successes plus one proven N/A), all 120 accounting rows, scope-correct macros, live identifier pairing, and clean independent review.

- [ ] **Step 5: Present the result without publishing to `sl`**

Report source commits, exact CFFF paths, test counts, all task/metric tables, duplicate/confound caveats, runtime, and conclusion about TACCO correctness. Do not push or merge into `sl` until the user explicitly requests it.
