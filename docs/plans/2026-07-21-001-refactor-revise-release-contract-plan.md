---
title: "refactor: Establish a trustworthy REVISE 0.1.0 release contract"
type: refactor
date: 2026-07-21
execution: code
deepened: 2026-07-21
---

# refactor: Establish a trustworthy REVISE 0.1.0 release contract

## Summary

This plan turns the current unified reconstruction branch into a locally verifiable `0.1.0rc1` candidate: one OT configuration surface, truthful POT/TACCO execution, exact Spot SR quotas, real preflight and lifecycle evidence, an installed CLI, optional scientific extras, and release/repository gates. External repository replacement and publication remain explicit final gates and cannot be marked complete by local code alone.

---

## Problem Frame

The branch already contains substantial POT/TACCO integration and a verified iST local-OT routing fix, but its public configuration, route marker, execution telemetry, and package metadata still disagree. The audit also found correctness bugs in Spot SR allocation and sST filtering, a dense `N x N` graph operation, import-time process mutation, a dry-run that does not inspect data, success-only provenance, one tracked regression file, and no release-grade build or repository gates.

The goal is not to redesign the scientific algorithms or modernize the whole repository. The goal is a small set of enforceable contracts whose evidence survives an installed-package run, a failed run, a clean export, and finally a new canonical repository and public tag.

---

## Requirements

### Execution control and traceability

- R1. A tracked release-loop ledger maps every audit ID to exactly one active unit, deferred item, context record, healthy check, or out-of-scope decision and records the current coordination state without replacing Git, CI, or release evidence.
- R2. A machine check rejects unknown states, duplicate or missing audit IDs, invalid dependencies, and malformed evidence references; it does not certify that a claimed test or review actually occurred.
- R3. Each code implementation unit follows test-first execution, focused verification, specification review, code-quality review, root review, and an incremental commit before dependent work proceeds. Read-only U13 and operational U12 use observation and cutover checklists instead.

### OT and scientific behavior

- R4. `ot.ga` and `ot.lr` are the only GA/LR solver selectors; `--ot-method` remains an explicit shorthand that overrides both only when supplied.
- R5. Requested, attempted, and completed GA/LR solvers come from real execution branches; TACCO absence, unsupported version, stale output, or incompatible conditioning fails closed without POT fallback.
- R6. Spot SR produces the historical rounded exact quotas, uses globally optimal raw-score PM assignment when PM is present, and randomly assigns exact-quota labels to positions when PM is absent.
- R7. Reconstruction-reachable scientific contracts cover NRMSE orientation, label alignment, masked local OT, sST `min_cells`, invalid `svc_completeness=false`, and row-order metric limitations without claiming biological validation.
- R8. Spatial-score calculation is `O(nnz)` in the graph, and importing `revise` does not mutate Numba, Matplotlib, or hash-seed process settings.

### Runtime truth and product contract

- R9. Dry-run resolves the same input paths as a full run, opens H5AD inputs in backed mode, validates route-required metadata and compatibility, writes only preflight/log evidence, and performs no scientific reconstruction.
- R10. Runs expose five umbrella stages with `pending`, `running`, `succeeded`, `failed`, `skipped`, and `interrupted` states; run status distinguishes handled success, failure, interruption, and later-detected incomplete abrupt termination.
- R11. Run provenance uses semantic configuration and content identities, records solver telemetry and artifact hashes, and excludes timestamps and absolute paths from semantic equivalence.
- R12. The installed command is `revise-reconstruct`; the root script is only a compatibility wrapper, and the public result path plus canonical run directory are the only new output contracts.

### Packaging, claims, and release identity

- R13. Base installation contains reconstruction essentials; TACCO, pathway, CCI, trajectory, and SpatialData dependencies are optional and lazily imported at their use sites.
- R14. The candidate supports Python 3.10 and 3.11 with 3.11 primary, builds sdist and Wheel once, tests the built artifacts outside the checkout, and preserves tested constraints as evidence.
- R15. CI carries independent unit, integration, installed-CLI, package, docs, and repository gates; a tag workflow aggregates their immutable evidence without collapsing it into one mega-manifest.
- R16. Public documentation states only tested solver, metric, output, and scale behavior; DOI, BibTeX, author roles, contacts, scientific owners, and unverified external data identities are never inferred.
- R17. Executed gallery artifacts exist and are checksummed before source notebook outputs are removed; clean export contains no legacy Git objects, ignored runtime files, generated docs, or unapproved large files.
- R18. Official `0.1.0rc1` is built and published only from the new canonical repository's public tag after a fresh clone passes every gate; RC maps to docs `latest`, and only final `0.1.0` may map to `stable`.

---

## Key Technical Decisions

- **Separate the decision artifact from coordination state.** This plan remains immutable as a design record; `release/0.1.0rc1/status.json` carries audit mapping and current unit coordination, while Git, focused tests, CI artifacts, reviews, and release manifests remain authoritative evidence.
- **Use one small state checker.** `tools/check_release_state.py` validates shape, dependencies, evidence locators, and the complete 66-ID disposition. It is not a workflow engine and cannot prove that external evidence is truthful.
- **Use serial subagent implementation in the shared checkout.** Core units overlap in configuration, adapters, framework, and packaging files. Parallel work is reserved for read-only review or file-disjoint checks; subagents never stage or commit in the shared directory.
- **Delete the route-level OT marker.** The existing `OTSolver` registry is non-executing and can contradict the kernels. Strategy and platform registries remain; no replacement solver plugin registry is introduced.
- **Keep numerical parameters nested under their consumer.** `ot.ga.pot`, `ot.lr.pot`, and `ot.impute` separate solver selection from POT parameters. Gene imputation still selects its solver through `ot.lr.solver`.
- **Preserve Spot SR historical rounding.** Quotas use NumPy rounding, add any deficit to the first stable maximum category, and subtract excess from stable smallest nonzero categories. A different apportionment algorithm would change established behavior.
- **Use assignment, not greedy repair, for PM.** Expanding quota slots and solving a linear sum assignment maximizes the sum of raw PM scores while enforcing the exact quota in one global decision.
- **Treat dry-run as a real, bounded preflight.** It may create a run envelope, log, and `preflight.json`, but never a reconstructed H5AD. Backed metadata checks do not claim that every expression value is count-like or biologically suitable.
- **Wrap existing ownership rather than redesign runners.** Five stage events surround the current runner boundaries; `solve_ot` remains the local-refinement umbrella and skipped stages are explicit.
- **Write the run envelope before validation.** Handled exceptions mark the current stage failed and later stages skipped; handled interruption marks the current stage interrupted and later stages skipped. Abrupt death may leave the current stage running and later stages pending, which inspection reports as incomplete without fabricating terminal events.
- **Separate release, run, and application manifests.** This work implements release and run manifests. The sample/figure application registry remains a later owner-governed artifact.
- **Use content identity for evidence.** Input roles and file contents use streaming hashes; semantic configuration excludes location-only fields. Raw H5AD bytes are not used as a cross-environment numerical-equality claim.
- **Package optional domains independently.** `tacco`, `pathway`, `cci`, `trajectory`, and `spatialdata` extras match actual imports. TACCO is optional to install but mandatory to exercise whenever advertised.
- **Export tracked content, never copy a working directory.** The future canonical tree comes from an exact verified commit through `git archive` or an explicit tracked allowlist, followed by object, file, symlink, and transfer checks.
- **Use the old repository only as a staging implementation area.** Its artifact can rehearse the release, but it cannot become the official RC after the canonical repository identity changes.
- **Keep the final release manifest detached from the tagged source tree.** The repository tracks a schema and pre-tag template. Tag CI fills the final manifest with artifact, CI, and documentation identities and publishes it as an immutable release asset without committing back to the tag.

---

## High-Level Technical Design

### Configuration, execution, and evidence flow

```mermaid
flowchart TB
  CLI["CLI or Python API"] --> CFG["Strict merged configuration"]
  CFG --> PREFLIGHT["Shared input resolution and preflight"]
  PREFLIGHT --> GA["Global anchoring: POT or TACCO"]
  GA --> LR["Local refinement: POT or TACCO"]
  LR --> FINAL["Finalize public result"]
  FINAL --> EVAL["Evaluate or explicitly skip"]
  PREFLIGHT --> RUN["Atomic run manifest"]
  GA --> RUN
  LR --> RUN
  FINAL --> RUN
  EVAL --> RUN
  RUN --> OUT["Canonical run directory and public result"]
```

### Stage and run lifecycle

```mermaid
stateDiagram-v2
  [*] --> running
  running --> succeeded: all required stages complete
  running --> failed: handled exception
  running --> interrupted: SIGTERM or KeyboardInterrupt handled
  running --> incomplete: later inspection finds stale running state
  state "stage state" as stage {
    [*] --> pending
    pending --> running
    pending --> skipped
    running --> succeeded
    running --> failed
    running --> interrupted
  }
```

### Verification and publication gates

```mermaid
flowchart TB
  FREEZE["Legacy external fact freeze"] --> RED["Expected failing test"]
  RED --> GREEN["Minimal implementation"]
  GREEN --> FOCUSED["Focused tests pass"]
  FOCUSED --> SPEC["Independent specification review"]
  SPEC --> QUALITY["Independent quality review"]
  QUALITY --> ROOT["Root evidence review"]
  ROOT --> COMMIT["Incremental commit and ledger update"]
  COMMIT --> LOCAL["Local candidate gates"]
  LOCAL --> EXPORT["Clean export and gallery gates"]
  EXPORT --> CUTOVER["Explicitly authorized external cutover"]
  CUTOVER --> CLONE["Fresh canonical clone verification"]
  CLONE --> RC["Tag and publish exact tested artifacts"]
```

### Recoverable external cutover

```mermaid
flowchart TB
  PRE["Read live state and preflight"] --> NOTICE["Legacy migration notice"]
  NOTICE --> RENAME["Rename and archive legacy"]
  RENAME --> CREATE["Create canonical repository"]
  CREATE --> PUSH["Push exact verified clean root"]
  PUSH --> PROTECT["Restore protections and integrations"]
  PROTECT --> VERIFY["Fresh canonical clone verification"]
  VERIFY --> TAG["Create RC tag"]
  TAG --> BUILD["Build and test exact artifacts"]
  BUILD --> PUBLISH["Publish immutable artifacts and gallery"]
  PUBLISH --> DOCS["Map latest documentation"]
```

---

## Scope Boundaries

### Active scope

- Correctness and release-truth work represented by U1-U19.
- A local staging candidate, clean-export rehearsal, and external cutover runbook.
- Minimal documentation needed to make supported and unsupported behavior unambiguous.

### Deferred to Follow-Up Work

- Dense GA expression handling, dense SR tensors, dense imputation blocks, remaining row/LIL top-k paths, and a formal supported-scale envelope (`PERF-03` through `PERF-06` as noted below).
- Splitting `revise/backend/adapters.py`, redesigning the facade, and migrating all legacy notebook/benchmark output layouts.
- An application/sample/figure manifest, official data IDs, and a broader scientific narrative.
- Cross-environment bitwise H5AD equality or claims of biological parity between POT and TACCO.

### Outside this plan

- Gene-panel/gene-dropout correctness and duplicate scientific-evidence accounting (`SCI-01`, benchmark portion of `NEW-09`).
- Redesigning normalized-shape metrics or row-order SSIM (`SCI-03`, `NEW-03`).
- Guessing DOI, BibTeX, authorship, contacts, scientific content owners, or release approvers.
- Performing GitHub/PyPI/Read the Docs/Zenodo writes without separate explicit authorization at U12, except the separately authorized durable gallery freeze required before U18 may strip notebooks.

---

## Implementation Units

### U13. Freeze legacy external release facts before remediation

**Goal:** Preserve the mutable GitHub, PyPI, Read the Docs, and data-release facts that later migration and release evidence must explain.

**Requirements:** R14-R18.

**Dependencies:** None. This is Gate 0 and precedes U1; its read-only external collection does not authorize any external mutation. An unavailable service or artifact is recorded as unresolved and does not indefinitely block local remediation.

**Files:**

- Create `release/legacy/legacy-release-index.json`; keep downloaded legacy binaries and raw service responses in an external evidence artifact, and track only normalized metadata, its evidence locator, sizes, and hashes.
- Create `tests/test_legacy_release_index.py`.
- Modify `.gitignore` narrowly so this Gate 0 regression file is tracked before U1 opens the full test surface.
- Create `tools/check_legacy_release_index.py` only if the index cannot be validated by the U13 test without duplicating logic.

**Approach:** Observe live repository, package-index, documentation, and data-release state before code or migration changes. Download available legacy sdist/Wheel files into external evidence storage and record filename, source URL, evidence locator, size, SHA-256, publish time, and visible metadata. Record repository refs and documentation/data identities separately. The index describes an observed legacy lineage; it does not upgrade old artifacts to currently verified releases. Freeze new `0.0.x` publication and stable-channel promotion as an operational precondition, while leaving external systems unchanged.

**Execution note:** Treat every live value as unknown until observed. Use primary service/API evidence and preserve raw responses or immutable hashes without copying secrets into the repository.

**Patterns to follow:** Use streaming SHA-256 and explicit source roles; keep legacy release identity separate from the U17 release-manifest template and U12 detached final manifest.

**Test scenarios:**

- Every downloaded legacy artifact has a matching filename, URL, byte size, SHA-256, observed publish time, and source record.
- A changed or truncated local artifact fails checksum validation.
- Missing or inaccessible historical artifacts are recorded as unresolved observations rather than silently omitted.
- Repository, package, docs, and data records remain distinct and do not masquerade as a single verified release.
- No external repository, package, documentation, or data state changes during this unit.

**Verification:** The legacy index validates against every available downloaded byte set and preserved observation, and a reviewer can distinguish confirmed observation, unavailable fact, and inference. Gate 0 is satisfied by a complete observation attempt and honest unresolved records, not by pretending every historical artifact is reachable.

### U1. Establish the release-loop evidence carrier

**Goal:** Make audit coverage, unit dependencies, current coordination state, and evidence locations machine-checkable before behavior changes begin.

**Requirements:** R1-R3, R15.

**Dependencies:** U13.

**Files:**

- Create `release/0.1.0rc1/status.json`.
- Create `tools/check_release_state.py`.
- Create `tests/test_release_state.py`.
- Modify `.gitignore` to track the complete test and release tooling surfaces.
- Create `.github/workflows/ci.yml` with a minimal focused carrier that later units extend through separate jobs.

**Approach:** Define coordination states `pending`, `in_progress`, `verified`, `blocked`, `deferred`, and `out_of_scope`. Record audit IDs, dependencies, owner, evidence locators, and blocker reason. The checker validates structure, references, and full audit-ID coverage but never promotes state or treats field presence as proof. Git commits, test reports, independent reviews, CI, and release assets provide the evidence to which the ledger points.

**Execution note:** Write state-schema and coverage tests first. Verify their expected failures before adding the checker and initial ledger.

**Patterns to follow:** Use the existing JSON provenance style in `revise/framework.py`; keep the checker dependency-free like the small root utilities.

**Test scenarios:**

- A complete initial ledger with all audit IDs exactly once is accepted.
- A duplicate, omitted, or unknown audit ID is rejected with the offending identifier.
- A unit with an unknown dependency or invalid state is rejected.
- A malformed or missing evidence locator is rejected, while a syntactically valid locator is not treated as proof of its content.
- Deferred and out-of-scope audit records remain visible but do not count as verified fixes.
- CI can discover more than `tests/test_ist_local_ot.py` after the ignore policy changes.

**Verification:** The state checker passes on the repository ledger, fails on each malformed fixture, and the carrier CI runs at least the existing iST test plus its own schema tests; no completion claim relies on the ledger alone.

### U2. Migrate to the single OT configuration contract

**Goal:** Remove conflicting solver selectors and make mixed GA/LR choices representable through one strict schema.

**Requirements:** R4, R5, R7.

**Dependencies:** U1.

**Files:**

- Modify `revise/revise.yaml`.
- Modify `revise/config/loader.py`.
- Modify `revise/config/runner_conf.py`.
- Modify `revise/backend/adapters.py`.
- Modify `revise/backend/contracts.py`.
- Modify `revise/backend/plugins.py`.
- Modify `revise/backend/registry.py`.
- Modify `revise/framework.py`.
- Modify `revise/recon/context.py`.
- Modify `reconstruct.py` pending its later move into the package.
- Create `tests/test_ot_config.py`.
- Extend `tests/test_ist_local_ot.py`.

**Approach:** Adopt `ot.ga.solver`, `ot.ga.pot`, `ot.lr.solver`, `ot.lr.pot`, and `ot.impute`. Reject legacy `annotate.mode`, `local_ot.method`, `runtime.ot_solver`, `ot.global`, and `ot.local` with a concise migration error. Remove the non-executing `OTSolver` contract and registry while retaining platform, counterfactual, and strategy registries. `--ot-method` defaults to no override and sets both solvers only when explicitly present. Reject `svc_completeness=false` before input resolution.

**Execution note:** Start with failing default, mixed-solver, CLI precedence, legacy-rejection, all-route mapping, and false-completeness tests.

**Patterns to follow:** Preserve strict-key behavior in `revise/config/loader.py` and the existing `_cfg_get` adapter mapping style.

**Test scenarios:**

- Default configuration resolves POT for both GA and LR with the established POT parameters.
- Each of the four POT/TACCO GA/LR combinations reaches every declared reconstruction route's runner configuration.
- Explicit `--ot-method tacco` overrides both stages; an omitted flag preserves mixed config and `--set` values.
- Each removed key fails with its replacement path, and no runtime source retains the route-level marker.
- Gene imputation reads solver choice from LR and numerical parameters from `ot.impute`.
- `svc_completeness=false` fails before any path or H5AD access.

**Verification:** Strict configuration, all declared route profiles, CLI precedence, and absence of legacy runtime keys are proven by focused tests and a source scan.

### U3. Make POT/TACCO execution fresh, fail-closed, and observable

**Goal:** Ensure every advertised solver path invokes the intended implementation and records only what actually ran and completed.

**Requirements:** R5, R7, R11.

**Dependencies:** U2.

**Files:**

- Modify `revise/backend/kernels/global_anchoring.py`.
- Create `revise/backend/ops/tacco_runtime.py`.
- Modify `revise/backend/ops/local_ot.py`.
- Modify `revise/backend/kernels/local_anchoring.py`.
- Modify the five remaining direct local-OT callers in
  `revise/backend/runners/sp_svc_application.py`,
  `revise/backend/runners/sp_svc_benchmark.py`,
  `revise/backend/runners/sc_svc_sr_application.py`,
  `revise/backend/runners/sc_svc_sr_benchmark.py`, and
  `revise/backend/runners/sc_svc_impute_benchmark.py`.
- Modify `revise/backend/adapters.py`.
- Modify `revise/recon/context.py`.
- Modify `revise/framework.py`.
- Modify `reconstruct.py`.
- Modify `.github/workflows/ci.yml` to add the real-TACCO optional-environment job after local routing tests pass.
- Create `tests/test_solver_routing.py`.
- Create `tests/test_tacco_global_freshness.py`.
- Create `tests/integration/test_tacco_solver_smoke.py`.

**Approach:** Use a run-unique TACCO result key, accept only output created under that key, validate it, move it to the canonical label column, and remove the temporary key. Execution callbacks record requested before dispatch, attempted on branch entry, and completed only after validated return; LR records one attempted/completed pair per physical solver invocation. Missing TACCO or any version other than the explicitly verified `0.5.0` fails with an actionable error and never falls back to POT. Real TACCO integration is an optional-environment CI job but a mandatory release gate. Keep configuration coverage for all 10 public profiles distinct from execution coverage for the six physical LR caller families.

**Execution note:** First prove that stale/no-op TACCO output can pass the current implementation and that requested config can differ from the old marker; then implement the smallest freshness and telemetry changes.

**Patterns to follow:** Retain the current solver validation and marginal continuation in `revise/backend/ops/local_ot.py`; extend rather than duplicate it.

**Test scenarios:**

- A stale canonical TACCO key cannot satisfy a new GA invocation.
- A no-op or malformed TACCO annotator fails instead of reusing old labels.
- POT and TACCO GA/LR branches each emit requested, attempted, and completed in the correct order.
- An exception after attempted but before validation omits completed and reports no fallback.
- An empty stabilized LR support records no attempted/completed event, while repeated LR calls keep independent call numbers and order.
- TACCO missing or not exactly version 0.5.0 fails closed; a base-only environment still runs POT.
- A real supported TACCO 0.5.0 install completes one synthetic GA and one synthetic LR without research-data downloads; all 10 profiles and six physical LR caller families have separate routing/caller evidence.

**Verification:** Fake failure-path tests and real optional-environment smokes agree on solver identity, call count, freshness, and no-fallback behavior.

### U4. Enforce exact Spot SR quotas and allocation semantics

**Goal:** Produce exact historical quotas and deterministic, valid assignments with and without PM.

**Requirements:** R6, R11.

**Dependencies:** U2.

**Files:**

- Modify `revise/backend/kernels/spot_sr.py`.
- Modify `revise/config/runner_conf.py` only if the existing seed cannot reach the kernel.
- Modify `revise/backend/adapters.py` only for the same seed propagation.
- Create `tests/test_spot_sr_quota.py`.
- Create `tests/test_spot_sr_assignment.py`.

**Approach:** Validate finite, nonnegative contributions whose rows sum approximately to one. Compute quotas with NumPy rounding, stable first-maximum deficit repair, and stable ascending nonzero excess repair. With PM, expand cell-type quota slots and solve maximum raw-score assignment. Without PM, construct exact-quota labels and permute their positions with `default_rng(seed)`. Reject missing/extra/duplicate/colliding/nonfinite PM contracts and remove the incomplete-allocation branch.

**Execution note:** Build table-driven quota examples and a brute-force small-matrix PM oracle before changing the kernel.

**Patterns to follow:** Preserve the first-commit quota behavior and current category order; reuse existing seed plumbing where available.

**Test scenarios:**

- Ties-to-even rounding, deficit, multi-step excess, stable ties, zero categories, and a one-cell spot all return nonnegative integer quotas with exact totals.
- Invalid row sums, negative, NaN, or infinite contributions fail before assignment.
- PM assignment matches a brute-force optimum for small matrices and exact quota for every category.
- PM rows/classes that are missing, extra, duplicated, normalized-colliding, or nonfinite fail closed.
- Missing PM preserves the exact composition while two seeds can change positions and one seed reproduces them.
- The output contract makes no localization, niche, or CCI claim for random allocation.

**Verification:** Property-style quota checks, oracle comparisons, and seeded repeatability pass without any greedy repair fallback.

### U5. Remove the quadratic spatial-score allocation

**Goal:** Replace the confirmed dense observation-by-observation graph operation with an equivalent sparse-edge calculation.

**Requirements:** R8.

**Dependencies:** U1.

**Files:**

- Modify `revise/backend/kernels/graph_cluster.py`.
- Create `tests/test_graph_cluster_spatial_score.py`.

**Approach:** Compare labels only at COO edge row/column indices, weight same-label edges by the stored graph values, and reduce by source observation. Do not expand this unit into other dense expression or SR paths.

**Execution note:** First encode the current dense formula on small fixtures and prove the production path still attempts a dense square allocation.

**Patterns to follow:** Reuse the existing sparse COO/CSR conventions in graph runners.

**Test scenarios:**

- Sparse spatial scoring equals the old formula for weighted edges, self-loops, isolated nodes, CSR, and COO inputs.
- A guard detects any attempted dense `(n_obs, n_obs)` construction.
- A larger sparse ring smoke scales with edge count without claiming a general performance envelope.

**Verification:** Numerical equivalence holds on bounded fixtures and the implementation allocates no observation-square intermediate.

### U14. Enforce public sST and runtime validation contracts

**Goal:** Fix the confirmed `min_cells` misuse and keep reconstruction-reachable input and critical runtime checks effective under optimized Python.

**Requirements:** R7, R9.

**Dependencies:** U2.

**Files:**

- Modify `revise/backend/runners/application_svc.py`.
- Modify only public-contract assertion sites in `revise/backend/runners/benchmark_svc.py`, `revise/backend/runners/sc_svc_application.py`, `revise/backend/runners/sc_svc_sr_application.py`, `revise/backend/runners/sc_svc_sr_benchmark.py`, and `revise/backend/runners/sp_svc_application.py`.
- Create `tests/test_runtime_validation_errors.py`.
- Create `tests/test_sst_min_cells.py`.

**Approach:** Change the two sST filter calls to `min_cells`. Replace only assertions that validate public inputs or critical reconstruction invariants with explicit, contextual exceptions; leave analysis-only and unreachable internal assertions untouched.

**Execution note:** Use an AnnData fixture that produces different genes under `min_counts` and `min_cells`, and run public invalid-input cases under optimized Python before modifying the runners.

**Patterns to follow:** Follow existing explicit validation errors in `revise/backend/ops/local_ot.py` and include path, field, expected, and actual values where applicable.

**Test scenarios:**

- The actual sST application route filters genes by expressing-cell count rather than total counts.
- Public missing fields, empty overlap, invalid mapping, and corrupted critical state fail with contextual exceptions.
- The same invalid cases fail under optimized Python, proving behavior does not depend on `assert`.
- Unrelated analysis helpers and internal assertions remain unchanged.

**Verification:** The sST regression fixture and optimized-Python validation suite pass without a whole-repository assertion rewrite.

### U15. Lock the existing scientific alignment and metric contracts

**Goal:** Convert current candidate repairs for NRMSE orientation, label alignment, support masks, and final output identity into tracked regression evidence, applying only defects exposed by those agreed contracts.

**Requirements:** R7, R16.

**Dependencies:** U3, U14.

**Files:**

- Verify and, only for a failing agreed contract, minimally modify `revise/recon/pipeline.py`.
- Verify and, only for a failing agreed contract, minimally modify `revise/backend/ops/posterior_conditioning.py`.
- Verify and, only for a failing agreed contract, minimally modify `revise/backend/kernels/graph_aggregate.py`.
- Verify relevant application and benchmark runner outputs under `revise/backend/runners/` without restructuring those runners.
- Create `tests/test_scientific_contracts.py`.

**Approach:** Characterize ground-truth/prediction order, semantic-label identity, mask/padding behavior, zero-support identity, and final application/benchmark alignment. Constant and zero-mean metric behavior is recorded as the current undefined proof boundary; this unit does not invent a replacement metric value or aggregation rule. Any unexpected failure outside these named contracts blocks the unit and becomes a separately scoped defect rather than an opportunistic algorithm change.

**Execution note:** Tests for already-present NEW-01, NEW-02, and NEW-05 behavior may pass immediately only after a mutation check or historical counterexample proves they would detect the old defect; new behavior still follows a failing test.

**Patterns to follow:** Reuse current semantic-label alignment and hard-support helpers instead of adding another alignment layer.

**Test scenarios:**

- NRMSE receives ground truth then prediction on a non-symmetric fixture.
- Constant and zero-mean cases reproduce and document the current undefined behavior without being promoted to a finite accuracy claim.
- Reordered labels succeed, while missing, extra, null, duplicate, and normalized-colliding labels fail before positional conversion.
- Masking, padding, and zero-support behavior preserve the agreed identity for both application and benchmark outputs.
- Final labeled outputs remain aligned after application and benchmark routing.

**Verification:** Tracked tests prove the named scientific contracts and their proof limits without adding a new metric or biological-parity threshold.

### U6. Remove import-time host mutation

**Goal:** Make importing the package safe for the host process and restore normal JIT behavior.

**Requirements:** R8, R13.

**Dependencies:** U2, U3.

**Files:**

- Modify `revise/__init__.py`.
- Modify `revise/utils/deterministic.py`.
- Delete `revise/utils/optional_deps.py`.
- Modify `revise/utils/__init__.py`.
- Modify `revise/backend/adapters.py`.
- Modify `revise/analysis/services.py`.
- Modify `revise/analysis/bio.py`.
- Modify `reconstruct.py` comments or bootstrap behavior.
- Create `tests/test_import_side_effects.py`.
- Extend `tests/integration/test_tacco_solver_smoke.py`.

**Approach:** Remove package writes to `NUMBA_DISABLE_JIT`, Numba cache, `MPLCONFIGDIR`, and runtime `PYTHONHASHSEED`, and remove the gseapy `sys.modules` stub. Determinism is expressed through explicit RNG objects and stable ordering, while optional packages are imported lazily at their real use sites. Test fresh processes in both `revise -> tacco` and `tacco -> revise` import orders.

**Execution note:** Capture subprocess environment and a small compiled-kernel behavior before deleting the mutations.

**Patterns to follow:** Keep `revise/__init__.py` an export surface, not a runtime bootstrapper.

**Test scenarios:**

- Import preserves pre-existing values and leaves absent variables absent.
- Both import orders succeed in a TACCO-enabled environment.
- A small Numba function remains JIT-capable after importing `revise`.
- A real TACCO smoke still works without package-owned cache directories.
- Missing optional analysis dependencies do not inject fake modules into `sys.modules`.
- Seeded semantic output remains stable through explicit RNG and ordering.

**Verification:** Fresh subprocess evidence proves host environment preservation and does not rely on the parent test runner's import state.

### U7. Implement truthful lifecycle, failure, and run provenance

**Goal:** Produce a parseable run envelope for success, skip, failure, interruption, and later-detected incomplete runs.

**Requirements:** R10, R11.

**Dependencies:** U2, U3, U15.

**Files:**

- Modify `revise/recon/context.py`.
- Modify `revise/recon/pipeline.py`.
- Modify `revise/framework.py`.
- Modify `revise/backend/adapters.py` only where stage ownership or artifact identity is emitted.
- Modify `revise/utils/provenance.py` for atomic status and content identities; add no second provenance subsystem.
- Create `tests/test_lifecycle_trace.py`.
- Create `tests/test_failure_provenance.py`.
- Create `tests/test_run_manifest.py`.

**Approach:** Replace string traces with a small stage wrapper around the five umbrella stages and initialize all as pending. Entering work sets running. A handled exception marks the current stage failed and all later stages skipped with `upstream_failure`; a handled SIGTERM or `KeyboardInterrupt` marks the current stage interrupted and later stages skipped with `run_interrupted`. Skipped stages have null start and duration. Abrupt death may leave running/pending states, which later inspection interprets as incomplete without rewriting history. Extend the existing provenance writer instead of introducing an event bus.

**Execution note:** Inject a controlled exception at every stage and observe the current absence or misclassification before adding the wrapper.

**Patterns to follow:** Use existing atomic JSON and final-provenance locations in `revise/framework.py`; preserve current runner ownership.

**Test scenarios:**

- All five stages record owner, start, duration, and exactly one terminal status on success.
- Dry-run records validation succeeded and the other four stages skipped with reasons.
- Application evaluate policy produces skipped rather than a false success.
- Each stage exception marks that stage failed and every later stage skipped with `upstream_failure`.
- SIGTERM and `KeyboardInterrupt` mark the current stage interrupted and every later stage skipped with `run_interrupted`; simulated abrupt death leaves running/pending states for incomplete detection.
- Requested/attempted/completed solver telemetry and artifact hashes survive success and partial failure correctly.

**Verification:** The manifest schema is parseable at every injected failure boundary and no success-only field is forged on failure or interruption.

### U8. Share real input resolution between dry-run and execution

**Goal:** Make preflight an honest predictor of route readiness without performing reconstruction.

**Requirements:** R9, R10.

**Dependencies:** U2, U7.

**Files:**

- Modify `revise/io/input_service.py`.
- Modify `revise/config/runner_conf.py` only to expose existing path rules without duplication.
- Modify `revise/backend/policies.py`.
- Modify `revise/framework.py`.
- Modify `revise/backend/adapters.py` to consume resolved specs rather than re-derive paths where needed.
- Create `tests/test_h5ad_preflight.py`.
- Create `tests/test_cli_dry_run.py`.

**Approach:** Add a pure route-aware input-spec resolution surface used by both preflight and full loading. Preflight opens each H5AD in backed read mode, validates file/readability, nonempty shape, unique axes, required `obs`/`obsm`/layers, finite coordinate shape, label columns, gene overlap, benchmark ground truth, solver dependency, and known conditioning incompatibilities, then closes every handle. The proof boundary explicitly excludes a full chunk scan of expression values unless later tests show it is required for a supported route.

**Execution note:** Tiny valid and invalid H5AD fixtures drive the contract; monkeypatch scientific kernels to fail if dry-run reaches them.

**Patterns to follow:** Consolidate existing path properties in `revise/config/runner_conf.py` and loading behavior in `revise/io/input_service.py`; do not create a second route registry.

**Test scenarios:**

- Dry-run and full run resolve identical role/path pairs for every declared route.
- Missing, corrupt, empty, duplicate-axis, missing-field, invalid-coordinate, and zero-gene-overlap inputs fail with role and path context.
- Known TACCO/conditioning incompatibility and missing TACCO fail during preflight.
- Backed handles close after both success and failure.
- No preprocess, GA, LR, final result H5AD, or evaluation code runs in dry-run.
- Only the documented preflight/log/run-envelope files are written.
- Output parent and canonical publication path readiness are validated without writing a scientific result.

**Verification:** A dry-run success proves route metadata readiness and its limited proof boundary; it cannot pass a fixture that the shared full loader would resolve differently.

### U9. Define the installed CLI, output contract, and optional dependency model

**Goal:** Make the package runnable outside the checkout with a minimal, honest dependency surface.

**Requirements:** R12-R14.

**Dependencies:** U2, U7, U8.

**Files:**

- Create `revise/cli.py` by moving the canonical implementation from the root script.
- Reduce `reconstruct.py` to a thin compatibility wrapper.
- Modify `pyproject.toml`.
- Modify optional use sites such as `revise/analysis/bio.py` where eager imports or stubs exist.
- Modify `application_sc_SVC_recon.py` for the missing JSON import only.
- Create `tests/test_cli_contract.py`.
- Create `tests/test_optional_dependencies.py`.
- Create `tests/test_legacy_sc_wrapper.py`.
- Create `tests/integration/test_installed_cli.py`.

**Approach:** Register `revise-reconstruct` through project scripts, keep distribution name `revise-svc`, set Python `>=3.10`, and define `tacco`, `pathway`, `cci`, `trajectory`, and `spatialdata` extras. Base import must not import optional packages. The canonical CLI publishes one platform result and links it to the run manifest; legacy wrappers remain explicit compatibility copies. The small sc-SVC wrapper fix is isolated from scientific recomputation.

**Execution note:** Build CLI and optional-dependency behavior tests against an installed artifact before changing package metadata and moving the entry point.

**Patterns to follow:** Preserve `reconstruct.py` route mapping and `revise/utils/io.py` run-directory builder; avoid a new output alias system.

**Test scenarios:**

- An installed Wheel provides help, version, preflight, and a minimal POT run without checkout or `PYTHONPATH`.
- Source checkout and installed command select identical routes and result paths.
- Base import succeeds with TACCO, gseapy, omicverse, and scvelo absent; choosing their features yields actionable extra-install errors.
- TACCO extra selects the supported 0.5 line; its absence never affects POT.
- Pathway, CCI, trajectory, and SpatialData extras cover the actual lazy import sites.
- The legacy sc wrapper emits its JSON summary with a mocked pipeline and no NameError.
- A failure while writing the public result marks `finalize` and the run failed rather than leaving a successful pipeline manifest.

**Verification:** Source, installed, and legacy compatibility entry points have distinct, tested roles, and dependency metadata matches import behavior.

### U10. Define semantic identity and cross-process determinism

**Goal:** Make run evidence distinguish semantic changes from location and timing noise.

**Requirements:** R6, R11.

**Dependencies:** U4, U6, U7, U15.

**Files:**

- Modify `revise/utils/deterministic.py`.
- Modify `revise/utils/provenance.py` and the U7 run-manifest writer.
- Create `tests/test_cross_process_determinism.py`.
- Create `tests/test_provenance_identity.py`.

**Approach:** Hash inputs by semantic role and streamed content. Derive a canonical configuration projection that retains data roles, seed, route, solver, and algorithm parameters while excluding output paths, run IDs, logs, and timestamps. Compare ordered semantic payloads across fresh processes with declared numerical tolerances rather than raw H5AD bytes.

**Execution note:** First demonstrate that stat-only fingerprints miss equal-size content changes and that location-only fields currently split equivalent evidence.

**Patterns to follow:** Extend current deterministic and provenance helpers; do not create benchmark-specific identity machinery.

**Test scenarios:**

- Moving identical inputs changes location metadata but not semantic identity.
- Changing any input byte, seed, route, solver, or semantic parameter changes identity.
- Equal-size and equal-mtime content changes are detected.
- Fresh processes produce equivalent ordered labels, numerical arrays within policy, solver trace, and semantic config hash while ignoring time and paths.
- Random Spot SR results are equal for one seed and may differ for a different seed while preserving quotas.

**Verification:** Semantic equivalence and difference boundaries are explicit, reproducible, and shared by run and release evidence.

### U16. Make benchmark orchestration foreground and failure-aware

**Goal:** Ensure the launcher reports aggregate child truth, forwards interruption, and leaves no orphaned jobs.

**Requirements:** R10, R15.

**Dependencies:** U7.

**Files:**

- Modify `benchmark_main.sh` and the smallest existing Python coordinator surface needed for bounded child tracking.
- Create `tests/test_benchmark_launcher.py`.

**Approach:** Keep the parent in the foreground, track bounded child processes, wait for every child, forward handled signals, record each child status, and exit nonzero when any child fails. Do not introduce a general scheduler.

**Execution note:** First prove the current launcher returns success before failed background children terminate.

**Patterns to follow:** Reuse the existing benchmark task list and command construction; change lifecycle ownership only.

**Test scenarios:**

- All successful children produce a zero parent exit and complete child records.
- One failed child produces a nonzero parent exit with its identity preserved.
- SIGTERM and keyboard interruption propagate to active children and leave no orphan process.
- Bounded concurrency starts no more than the configured number of children.

**Verification:** Parent exit, child records, signal propagation, and process cleanup agree for success, failure, and interruption.

### U17. Build and test exact distribution artifacts and release templates

**Goal:** Produce a reproducible local staging candidate without creating a release-manifest self-reference in the tagged source tree.

**Requirements:** R13-R15.

**Dependencies:** U3, U6, U8-U10, U16.

**Files:**

- Modify `.github/workflows/ci.yml`.
- Create `.github/workflows/release.yml`.
- Create tested constraint files under `constraints/`.
- Create `release/0.1.0rc1/release-manifest.schema.json` and `release/0.1.0rc1/release-manifest.template.json`.
- Create `tests/test_release_manifest.py`.
- Create `tests/integration/test_distribution_artifacts.py`.

**Approach:** Exercise Python 3.10 and 3.11 constraints. Build sdist and Wheel once per candidate and test those exact bytes outside the checkout. The Wheel contains runtime package code/data, license, entrypoint, and metadata; the sdist additionally contains source tests, constraints, schemas, and license. Record Python, build backend, setuptools, wheel, build isolation, and constraints identities. The tag workflow later fills a detached final manifest with tag, artifacts, CI, docs, support, and limitation evidence and publishes it without committing back to the tag.

**Execution note:** First demonstrate current missing entrypoint, artifact/source drift, and absent build-toolchain identity with artifact inspection tests.

**Patterns to follow:** Use one tag workflow as an aggregator while keeping each suite's report and hash independent.

**Test scenarios:**

- Wheel and sdist install independently outside the checkout and expose the expected package and entrypoint contracts.
- Wheel omits tests and constraints but contains packaged `revise.yaml`, license, code, and console metadata.
- Sdist contains tests, constraints, schemas, source, and license traceable to the candidate source tree.
- Python 3.10 and 3.11 each exercise their tested constraints; unsupported platforms remain absent.
- A populated detached-manifest fixture validates and cross-checks artifacts, source tag/tree, build toolchain, CI, docs, support, and limitations.
- The release workflow never commits a final manifest back to the immutable tag.

**Verification:** Exact staging artifacts pass clean installed smokes, and the schema/template can produce a self-consistent detached final manifest without changing tagged source.

### U11. Contain public scientific and product claims

**Goal:** Make README and Sphinx documentation describe only behavior proven by the candidate gates.

**Requirements:** R12, R16.

**Dependencies:** U3-U10, U14-U17.

**Files:**

- Modify `README.md`.
- Modify relevant files under `docs/source/`, including installation, configuration, concepts, quickstart, benchmark, and limitations surfaces.
- Extend `.github/workflows/ci.yml` with a strict docs job.
- Create documentation contract tests under `tests/test_documentation_contract.py`.

**Approach:** Document installed/source/paper entry paths, normalized-shape NRMSE and row-order SSIM proof limits, current constant/zero-mean behavior, random Spot SR localization limits, no-fallback TACCO behavior, and tested-only scale language. Keep full application narrative, official citation identities, and unverified owners out of the RC claim surface.

**Execution note:** Encode stale command, solver, output, and overclaim examples as failing documentation checks before editing prose.

**Patterns to follow:** Keep the existing Sphinx source structure and generate version/support references only from validated source templates and evidence.

**Test scenarios:**

- Strict docs build has no unapproved warning and installed/source/paper instructions each follow a real path.
- Metric, solver, Spot SR, output, and scale statements match tested behavior and never imply biological validation.
- Version and canonical links cannot be generated from an unvalidated release template.
- DOI, BibTeX, authorship, contacts, scientific owner, and official data identities remain absent or clearly pending owner input.

**Verification:** Documentation build and contract checks independently match implementation and package evidence.

### U18. Preserve the gallery before stripping notebook outputs

**Goal:** Create a checksummed external-gallery payload and working small static documentation views before modifying any executed source notebook.

**Requirements:** R16, R17.

**Dependencies:** U11, U17.

**Files:**

- Use ignored `release/0.1.0rc1/gallery-staging/` for the full executed bundle; do not add its binary payload to Git.
- Create `release/0.1.0rc1/gallery-manifest.source.json` with bundle checksum and planned Zenodo destination; the final immutable URL is supplied by U12 detached evidence.
- Modify `.gitignore` for the staging convention.
- Modify `application_sc_SVC_analysis_case.ipynb` and all source notebooks under `reproduce/` only after bundle validation passes.
- Replace tracked notebook symlinks under `docs/case/` and `docs/benchmark/` with small static derived views or documentation links that build offline.
- Create `tests/test_gallery_contract.py`.

**Approach:** Assemble the full executed notebooks and scientific outputs in ignored staging, compute a deterministic checksum, and render the small static views. Before modifying any source notebook, obtain explicit authorization, upload the exact bytes to durable versioned Zenodo storage, read them back, and verify the recorded locator and checksum. The repository carries the locator, checksum, and small derivatives, not the full bundle. If a draft is used, U12 publishes or maps that same frozen blob; it never rebuilds the bundle.

**Execution note:** Gallery verification failure, missing bundle, checksum mismatch, missing static view, or absence of a durable read-back-verified external locator leaves every source notebook byte unchanged and the unit blocked.

**Patterns to follow:** Preserve the existing gallery information architecture while replacing source-notebook symlink coupling deliberately.

**Test scenarios:**

- The staged bundle contains every output-bearing notebook and matches the recorded checksum.
- The durable Zenodo object can be read back byte-for-byte from its recorded locator before any notebook mutation.
- Missing bundle, checksum mismatch, unavailable static dependency, failed upload, or failed read-back fails closed before notebook mutation.
- Static gallery pages render offline with expected images, captions, links, and limitations.
- Only after a valid bundle exists do all source notebooks become output-free and all old symlinks disappear.
- Full executed bytes are rejected by repository tracking and remain external evidence.

**Verification:** Gallery content is durably recoverable from a read-back-verified external locator and renderable before source notebooks become clean, with a reversible pre-transform snapshot and checksum.

### U19. Prove the repository gate and clean-root export

**Goal:** Demonstrate that the future canonical repository can be created from the verified tracked tree without legacy objects, ignored state, generated outputs, or unapproved large files.

**Requirements:** R17, R18.

**Dependencies:** U17, U18.

**Files:**

- Create `tools/check_repository.py`.
- Create `tests/test_repository_gate.py`.
- Create `release/0.1.0rc1/export-manifest.schema.json`; generate the final export report outside the source tree to avoid self-reference.
- Generate `MIGRATION.md` as the provenance bridge inside the unrelated staging repository, not by committing a self-referential final tree hash to this source branch.
- Extend `.github/workflows/ci.yml` with repository and export-rehearsal jobs.

**Approach:** Enforce zero notebook outputs, generated build directories, tracked legacy binaries, unsafe symlinks, and unapproved files over 5 MiB. Current required assets may use a reason/owner/expiry allowlist; no general image optimization is introduced. Export only tracked content from an exact verified commit, initialize an unrelated local staging repository, add the migration bridge, create its clean root commit, and measure reachable objects, largest blobs, pack size, symlink modes, and actual local clone transfer. U12 must push this exact verified staging repository rather than re-exporting.

**Execution note:** Repository checks first fail on controlled notebook, generated, legacy-binary, symlink, and large-file fixtures.

**Patterns to follow:** Use Git object and transfer evidence from the newly initialized staging repository; `git archive` alone is not proof of object closure.

**Test scenarios:**

- Repository checks reject notebook outputs, generated docs, tracked legacy distributions, unsafe symlinks, and unapproved files over 5 MiB.
- The export omits ignored logs, caches, results, local-only validation material, and working-directory state while retaining official tracked tests.
- The staging repository has one clean root lineage, the expected tree contents, bounded largest blobs and pack size, and a measured local clone transfer.
- Its migration bridge records the legacy repository URL, exact source commit, tracked-file export, gallery transformation, license/authors, and legacy-index hash without importing legacy objects.
- Repeating from the same verified source and transformation inputs yields the same root tree; a changed input requires a new rehearsal.

**Verification:** The unrelated staging repository and its detached export report pass repository, object-closure, and clone-transfer gates and are frozen as U12 input.

### U12. Perform the recoverable external cutover and publish the RC

**Goal:** Convert the exact verified staging repository into the official canonical repository and release without losing provenance or overstating closure.

**Requirements:** R18.

**Dependencies:** U13, U19, explicit external authorization, and owner-supplied governance fields.

**Files:**

- Freeze the tagged source ledger before publication; do not commit U12 completion back into that tag.
- Generate detached `cutover-record.json`, final `release-manifest.json`, gallery publication evidence, and live-integration reports as CI or release assets.
- Change external repository, package, documentation, and Zenodo state only after the matching live-state check passes.

**Approach:** Refresh the U13 mutable observations, then execute an idempotent cutover state machine: preflight, legacy notice, legacy rename, legacy archive, canonical creation, exact root push, protection setup, integration setup, fresh-clone verification, tag, artifact build/test, publication, gallery publication, and docs mapping. Each state records observed live state, resume rule, rollback owner, and whether it is reversible. Before artifact publication, a failure aborts release. After immutable bytes publish, correction requires a new RC rather than overwrite. Tag CI builds once, tests exact bytes, publishes the detached final manifest, and maps `latest`; only final `0.1.0` may map `stable`.

**Execution note:** This unit is operational and must not start from implied consent. Read-only refresh may proceed, but rename/archive, repository creation, publication, Zenodo upload, and documentation channel changes require explicit authorization at the point of action.

**Patterns to follow:** Resume from live-state reads rather than assuming the previous command completed; use U19's exact staging repository and U17's manifest schema/template.

**Test scenarios:**

- Each cutover boundary has a simulated interruption with a deterministic resume or rollback outcome and named owner.
- Notice exists before archive, canonical namespace is never reused from an unverified export, and tag cannot occur before fresh-clone verification.
- A fresh clone from the new URL has the verified root lineage, tree, pack, transfer, and no legacy objects.
- Protection, CI, release environment, Trusted Publishing, documentation, and Zenodo identities are read back from live systems.
- Tag, commit, tree, version, build toolchain, artifact hashes, tests, support, limitations, gallery checksum/URL, and docs commit cross-check in detached evidence.
- RC changes only `latest`; published bytes are never overwritten, and any post-publication code change produces `rc2` or later.

**Verification:** The public clean clone and exact published artifacts reproduce the complete gate set, and the detached cutover/release records identify any incomplete external state without changing the immutable tag.

---

## Audit Disposition Trace

| Disposition | Audit IDs | Plan handling |
|---|---|---|
| Active solver/config | `NEW-04`, `NEW-06`, `ARCH-02` | U2-U3 |
| Active Spot SR | `SCI-04`, `SCI-05`, `SCI-06` | U2, U4 |
| Active science/data | `SCI-02`, `SCI-07`, `DATA-01`, `DATA-02`, `DATA-03`, `DATA-04`, `NEW-01`, `NEW-02`, `NEW-05` | U14-U15, U8-U9 |
| Active performance safety | `PERF-01`, `PERF-02` | U5-U6 |
| Active runtime truth | `ARCH-01`, `REP-01`, `REP-02`, `REP-03`, `NEW-07` | U7, U10, U16 |
| Active packaging/quality | `PKG-01`, `PKG-02`, `PKG-03`, `PKG-04`, `QA-01`, `QA-02`, `QA-03`, `QA-04`, `NEW-08` | U13, U1, U9, U16-U17, U12 |
| Active docs/repository/governance | `DOC-02`, `DOC-03`, `DOC-04`, `DOC-05`, `DOC-06`, `DOC-07`, `DOC-09`, `WEB-01`, `WEB-03`, `REPO-01`, `REPO-02`, `REPO-03`, `REPO-04`, `REPO-05`, `REPO-06`, `REPO-07`, `GOV-01`, `GOV-02`, `GOV-03`, `GOV-04` | U11-U12, U17-U19; owner fields remain blocked where stated |
| Claim-only or later performance | `SCI-03`, `PERF-03`, `PERF-04`, `PERF-05`, `PERF-06`, `NEW-03` | U11 limitations now; algorithm/scale work deferred |
| Deferred architecture/application | `ARCH-03`, `ARCH-04`, `DOC-08` | Deferred to follow-up |
| Context/healthy/superseded | `DOC-01`, `DOC-10`, `WEB-02`, `WEB-04` | Recorded and rechecked where applicable; not counted as fixes |
| Out of scope by owner decision | `SCI-01`, benchmark-claim portion of `NEW-09` | Explicitly out of scope; ordinary input/config hashes remain under U10 |

---

## System-Wide Impact

- **Users:** One installed CLI and one OT vocabulary reduce configuration ambiguity, but legacy keys become explicit migration errors rather than compatibility aliases.
- **Scientific users:** Exact quota and label checks can turn formerly silent or biased outputs into early failures. Documentation must explain that this is stronger contract enforcement, not proof of improved biology.
- **Developers:** Tests become tracked and CI-enforced; optional-domain imports can no longer rely on base installation side effects.
- **Operations:** Run status becomes usable after failure and interruption. External release operations remain separate from scientific run provenance.
- **Maintainers:** The clean repository will not share Git history with the legacy repository, so old clones require a documented re-clone rather than an unsafe fetch.

---

## Risks and Mitigations

| Risk | Impact | Mitigation |
|---|---|---|
| Broad config migration breaks hidden routes | A declared mode may silently use wrong defaults | Enumerate every route/profile in U2 tests and reject all legacy keys rather than dual-read them |
| Real TACCO behavior differs from fakes | Public solver claim is unproven | Require supported-version real GA, LR, and route smokes before advertising or publishing |
| Lifecycle wrapper overstates runner boundaries | Stage evidence becomes another facade | Keep five umbrella owners, record skipped explicitly, and do not claim finer-grained stages |
| Preflight duplicates path rules | Dry-run and full run drift | One pure resolution surface feeds both backed validation and full loading |
| Packaging work changes scientific imports | Base install or optional feature fails late | Base-only and each-extra clean-environment tests, with lazy imports at use sites |
| Notebook stripping destroys publication evidence | Documentation loses figures or reproducibility | Gallery bundle and render gate must pass before any source notebook output removal |
| Status file becomes performative | Ledger says complete while code is not | Treat it only as a coordination index; use Git, test reports, reviews, CI, and detached release evidence as authority |
| New repository breaks redirects and integrations | Users and releases point to inconsistent identities | Legacy notice, explicit archive, re-clone requirement, live integration checklist, rollback record |
| Work expands into all audit debt | Release never converges | Preserve deferred/out-of-scope categories and reject adjacent cleanup not tied to an R-ID |

---

## Documentation and Operational Notes

- `release/0.1.0rc1/status.json` is updated after each root decision and frozen before tagging; the plan body is not edited for progress, and U12 completion lives in detached cutover evidence.
- Code units link their expected failing test, focused pass, specification review, quality review, root decision, and commit. U13 records observations; U12 records live-state and operational checks.
- Full-suite instability is diagnosed separately from focused failures; a crashing interpreter is not relabeled as a product bug without a minimal reproduction.
- Owner-supplied DOI, authorship, contacts, scientific review role, RC approver, and final approver remain explicit publication blockers, not implementation assumptions.
- External system writes happen only after explicit authorization: U18 may freeze the exact gallery blob durably before notebook transformation, and U12 owns repository/package/docs cutover plus final gallery publication or mapping.

---

## Sources and Research

- `docs/superpowers/plans/2026-07-13-unified-reconstruct-tacco-local-ot.md` records the original unified CLI and local-OT intent; its old key names are superseded by R4.
- `docs/superpowers/specs/2026-07-13-unified-reconstruct-tacco-local-ot-design.md` records the original configuration split and unified-entry design constraints.
- `docs/superpowers/plans/2026-07-15-tacco-correctness.md` records the support-mask, label-alignment, and TACCO correctness work already present and needing characterization rather than reinvention.
- `docs/superpowers/specs/2026-07-15-tacco-correctness-design.md` records the scientific invariants and evidence boundaries reused by U3 and U15.
- `revise/revise.yaml`, `revise/config/loader.py`, and `revise/backend/adapters.py` show the currently split configuration and route translation surface.
- `revise/backend/ops/local_ot.py` and `revise/backend/kernels/global_anchoring.py` are the real solver boundaries; the route-level registry is not.
- `revise/framework.py`, `revise/recon/pipeline.py`, and `revise/recon/context.py` are the existing run/provenance skeleton to extend.
- `revise/backend/kernels/spot_sr.py`, `revise/backend/kernels/graph_cluster.py`, and `revise/backend/runners/application_svc.py` contain the bounded correctness and performance defects.
- `pyproject.toml`, `.gitignore`, `README.md`, and `docs/source/` define the current package, test carrier, public claims, and documentation surfaces.
