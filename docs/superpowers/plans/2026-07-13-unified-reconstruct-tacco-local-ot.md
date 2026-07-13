# Unified Reconstruction and TACCO Local OT Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Build a single `reconstruct.py` application entry point for hST, iST, and sST, with POT/TACCO global and local OT selection and one public H5AD output per platform.

**Architecture:** A focused solver adapter will preserve the existing POT call and add TACCO's public default `tacco.utils.solve_OT` path. Existing application runners will delegate graph coupling to that adapter, while the wrapper will select the package route, disable intermediate H5AD persistence, merge iST spatial and expression results by `SVC_cluster`, and write the platform-named output.

**Tech Stack:** Python, argparse, AnnData, NumPy, SciPy sparse matrices, POT, TACCO, pytest, REVISEPipeline.

---

## File Map

- Create `revise/backend/ops/local_ot.py`: validated POT/TACCO local coupling dispatch.
- Modify `revise/backend/ops/__init__.py`: export the solver helper.
- Modify `revise/revise.yaml`: add `local_ot.method: pot` default.
- Modify `revise/config/runner_conf.py`: expose `rec_ot_method` on hST/sST application configs.
- Modify `revise/backend/adapters.py`: translate `local_ot.method` into runner configs.
- Modify `revise/backend/runners/sp_svc_application.py`: delegate hST coupling.
- Modify `revise/backend/runners/sc_svc_sr_application.py`: delegate sST coupling.
- Create `reconstruct.py`: unified CLI, route mapping, strict iST merge, single output publication.
- Create local-only `tests/test_local_ot.py`: solver unit coverage.
- Create local-only `tests/test_reconstruct.py`: merge and CLI coverage.
- Create `output/reconstruct_tacco_validation.md`: measured functional and metric report.

### Task 1: Add the Local OT Solver Adapter

**Files:**
- Create: `revise/backend/ops/local_ot.py`
- Modify: `revise/backend/ops/__init__.py`
- Test: `tests/test_local_ot.py`

- [ ] **Step 1: Write failing solver dispatch tests**

Cover exact POT argument forwarding, TACCO marginal normalization and default-only call, non-finite input, zero mass, missing TACCO, invalid method, and TACCO reference-measure rejection.

```python
def test_tacco_uses_defaults(monkeypatch):
    calls = {}
    def solve_ot(a, b, cost):
        calls["args"] = (a, b, cost)
        return np.outer(a, b)
    monkeypatch.setitem(sys.modules, "tacco", fake_tacco(solve_ot))
    coupling = solve_local_ot([2, 2], [1, 3], [[0, 1], [1, 0]], method="tacco")
    assert np.allclose(calls["args"][0].sum(), 1)
    assert np.allclose(calls["args"][1].sum(), 1)
    assert coupling.shape == (2, 2)
```

- [ ] **Step 2: Run tests and verify the missing implementation failure**

Run: `PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 python3 -m pytest -p no:capture tests/test_local_ot.py -q`

Expected: import failure for `revise.backend.ops.local_ot`.

- [ ] **Step 3: Implement validated dispatch**

Define:

```python
def solve_local_ot(
    source_mass,
    target_mass,
    cost_matrix,
    *,
    method="pot",
    pot_reg=None,
    pot_reg_m=None,
    pot_reg_type=None,
    pot_verbose=False,
    pot_num_iter_max=5000,
    reference_measure=None,
): ...
```

The POT branch must reproduce the existing call. The TACCO branch must call `tacco.utils.solve_OT(source/source.sum(), target/target.sum(), cost)` with no optional TACCO arguments.

- [ ] **Step 4: Run focused tests**

Run: `PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 python3 -m pytest -p no:capture tests/test_local_ot.py -q`

Expected: all tests pass.

### Task 2: Route Application hST and sST Through the Adapter

**Files:**
- Modify: `revise/revise.yaml`
- Modify: `revise/config/runner_conf.py`
- Modify: `revise/backend/adapters.py`
- Modify: `revise/backend/runners/sp_svc_application.py`
- Modify: `revise/backend/runners/sc_svc_sr_application.py`
- Test: `tests/test_local_ot.py`

- [ ] **Step 1: Add failing config and runner delegation tests**

Assert the default merged config resolves `local_ot.method=pot`, an override accepts `tacco`, and both runners pass method plus the unchanged normalized cost and marginals to `solve_local_ot`.

- [ ] **Step 2: Add the default and runner config field**

Add:

```yaml
local_ot:
  method: pot
```

Add `rec_ot_method: str = "pot"` to `ApplicationSpConf` and `ApplicationScSrConf`, and map `_cfg_get(cfg, "local_ot", "method", default="pot")` in the corresponding adapters.

- [ ] **Step 3: Replace direct application coupling calls**

In hST and sST application runners, replace only the direct `ot.unbalanced.sinkhorn_unbalanced` block with `solve_local_ot`. Keep cost preparation, posterior conditioning, and graph aggregation unchanged.

- [ ] **Step 4: Run compile and focused tests**

Run: `python3 -m compileall -q revise`

Run: `PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 python3 -m pytest -p no:capture tests/test_local_ot.py -q`

Expected: compilation and tests pass.

### Task 3: Build Strict iST Merge and Unified CLI

**Files:**
- Create: `reconstruct.py`
- Test: `tests/test_reconstruct.py`

- [ ] **Step 1: Write failing merge tests**

Cover mean mapping, seeded random mapping, sparse input, spatial metadata preservation, expression `var` preservation, null cluster rejection, and exact cluster-set mismatch reporting.

```python
merged = merge_ist_svc(spatial, expr, mapping_mode="mean", seed=42)
assert merged.shape == (spatial.n_obs, expr.n_vars)
assert merged.obs_names.equals(spatial.obs_names)
assert merged.var_names.equals(expr.var_names)
```

- [ ] **Step 2: Implement `merge_ist_svc`**

Validate `SVC_cluster` in both inputs. Require equal non-null label sets. For sparse mean mode, construct a sparse cluster-by-gene mean matrix and index it by spatial cluster codes; for random mode, sample expression row indices with `numpy.random.default_rng(seed)`.

- [ ] **Step 3: Write failing CLI route tests**

Mock `REVISEPipeline.run` and assert:

```text
hST -> application_sp, hST:bin2cell, hST-SVC.h5ad
iST -> application_sc, iST:segmentation, iST-SVC.h5ad
sST -> application_sc_sst, sST:spot_size, sST-SVC.h5ad
```

Also assert `--ot-method tacco` supplies `annotate.mode=tacco`, `local_ot.method=tacco`, and `io.save_outputs=false`.

- [ ] **Step 4: Implement CLI and single-file publication**

Use `REVISEPipeline`, default iST to `sc.select_ct=all`, reject conflicting high-level `--set` keys, write `<output-root>/<sample-name>/<platform>-SVC.h5ad`, and print a JSON summary.

- [ ] **Step 5: Run focused tests**

Run: `PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 python3 -m pytest -p no:capture tests/test_reconstruct.py -q`

Expected: all tests pass.

### Task 4: Install TACCO and Run Functional Validation

**Files:**
- Verify: `reconstruct.py`
- Verify: `revise/backend/ops/local_ot.py`

- [ ] **Step 1: Install the declared optional dependency**

Run: `python3 -m pip install "tacco>=0.2"`

Expected: `python3 -c "import tacco; print(tacco.__version__)"` succeeds.

- [ ] **Step 2: Run the complete local test suite**

Run: `PYTEST_DISABLE_PLUGIN_AUTOLOAD=1 python3 -X faulthandler -m pytest -p no:capture tests/test_local_ot.py tests/test_reconstruct.py -q`

Expected: all tests pass with real TACCO import available.

- [ ] **Step 3: Run six application smoke paths**

Run the smallest available hST, iST, and sST inputs with `--ot-method pot` and `--ot-method tacco`. If a full dataset is too large for a smoke run, create deterministic temporary H5AD subsets under `/tmp` without modifying tracked data.

Expected for every path: exit code zero, one readable platform output, finite non-negative expression, and recorded OT provenance.

### Task 5: Measure POT/TACCO Differences and Report

**Files:**
- Create: `output/reconstruct_tacco_validation.md`

- [ ] **Step 1: Run isolated local-solver comparison**

Keep global annotation fixed to POT and switch only `local_ot.method`. Record runtime, output shape, failure rate, PCC, SSIM, MSE, NRMSE, and expression summary statistics.

- [ ] **Step 2: Run full-mode comparison**

Compare `annotate.mode=pot/local_ot.method=pot` against `annotate.mode=tacco/local_ot.method=tacco`. Add cell-type agreement and cluster distribution diagnostics.

- [ ] **Step 3: Write the validation report**

Document commands, environment/package versions, exact input scope, valid-sample metrics, total failures, threshold status, and limitations. Do not claim parity when a route fails or when metrics are computed on different row/gene sets.

- [ ] **Step 4: Run final source checks**

Run: `python3 -m compileall -q reconstruct.py revise`

Run: `git diff --check`

Expected: both pass.
