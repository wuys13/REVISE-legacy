# Unified Reconstruction and TACCO Local OT Design

## Objective

Add one package-backed `reconstruct.py` entry point for hST, iST, and sST application reconstruction. Support `pot` and `tacco` as user-facing OT methods, publish one platform-named H5AD result, and add TACCO-backed local graph coupling without changing the existing POT path.

## Route Contract

| Platform | REVISE route | Profile | Published output |
| --- | --- | --- | --- |
| hST | `hST:bin2cell` | `application_sp` | `hST-SVC.h5ad` |
| iST | `iST:segmentation` | `application_sc` | `iST-SVC.h5ad` |
| sST | `sST:spot_size` | `application_sc_sst` | `sST-SVC.h5ad` |

The script calls `REVISEPipeline` from the installed `revise-svc` package. `--ot-method` accepts `pot` and `tacco` and sets both the global annotation method and local OT method. POT remains the default.

## Local OT Backend

Introduce one local coupling helper used by application hST and sST refinement:

- `pot`: preserve the existing `ot.unbalanced.sinkhorn_unbalanced` call and arguments.
- `tacco`: normalize the two non-negative marginals independently, reuse the normalized local cost matrix, and call `tacco.utils.solve_OT(a, b, cost)` without passing optional TACCO parameters.

The helper validates shapes, finite values, non-negative marginals, positive marginal mass, and finite non-negative coupling output. A missing TACCO dependency produces an installation message for `revise-svc[annotation]`.

TACCO local OT supports the cost-conditioned posterior mode because conditioning is applied before the solver. It rejects the reference-measure posterior mode because TACCO's default `solve_OT` interface has no equivalent reference-measure argument.

The iST global pass remains controlled by `annotate.mode`. Its two local transfers use a dedicated local-anchoring kernel controlled by `local_ot.method`; that kernel constructs the same normalized annotation marginals and Bhattacharyya cost, then delegates POT or TACCO to the shared `solve_local_ot` contract. Global and local solvers can therefore be selected independently, while the public `--ot-method` option continues to set both to the same value.

## iST Merge Contract

The public iST output uses `sc_svc_spatial` as its row and spatial metadata backbone and `sc_svc_expr` as its gene and expression source. Both inputs must contain `SVC_cluster`, and their non-null cluster sets must match exactly.

Two mapping modes are supported:

- `mean` (default): calculate one mean expression vector per expression-side cluster and assign it to every spatial row in that cluster.
- `random`: independently sample one expression-side cell from the matching cluster for every spatial row, using `--seed` for reproducibility.

The merged object preserves spatial `obs`, `obsm`, and `obsp`; uses expression `var` and `varm`; records mapping provenance in `uns["revise_reconstruction"]`; and writes only `iST-SVC.h5ad` as the public result. Cluster mismatch, missing labels, duplicate-incompatible genes, or non-finite mapped expression fails explicitly.

## CLI and Output Behavior

Common required inputs are platform, data root, sample name, ST file, and sc-reference file. iST defaults to all cell types and mean mapping. The script forwards optional dotted `--set` overrides while rejecting conflicts with high-level options.

The pipeline's internal run artifacts remain untouched. The wrapper copies or constructs exactly one public file under `<output-root>/<sample-name>/` and prints a JSON summary containing route, OT method, run directory, final output path, shape, and iST mapping metadata.

## Validation

Unit coverage includes solver dispatch, numerical validation, missing TACCO, unsupported posterior combinations, iST mean mapping, seeded random mapping, cluster mismatch, sparse/dense matrices, metadata inheritance, CLI routing, and output naming.

Functional coverage runs hST, iST, and sST with POT and TACCO where input data permits. Outputs must be readable H5AD files with expected shape, finite non-negative expression, and complete provenance.

Metrics are evaluated in two layers:

1. Hold global annotation fixed and compare only local POT versus local TACCO using PCC, SSIM, MSE, NRMSE, mass diagnostics, runtime, and failure rate.
2. Compare complete POT and TACCO runs, additionally reporting label agreement and cluster-distribution changes.

The target for isolated local-solver parity is median PCC at least 0.95 and NRMSE at most 0.10. End-to-end differences are reported rather than treated as proof of correctness because global annotation also changes.
