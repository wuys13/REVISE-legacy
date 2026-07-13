#!/usr/bin/env python3
"""Unified package-backed entry point for hST, iST, and sST reconstruction."""

from __future__ import annotations

import argparse
import copy
import json
from pathlib import Path
from typing import Iterable

# Import the package before scientific dependencies so its runtime environment
# (notably NUMBA_DISABLE_JIT for TACCO compatibility) is applied consistently.
from revise.framework import REVISEPipeline

import numpy as np
from anndata import AnnData
from scipy import sparse


ROUTES = {
    "hST": ("application_sp", "bin2cell", "sp_svc"),
    "iST": ("application_sc", "segmentation", None),
    "sST": ("application_sc_sst", "spot_size", "sc_svc_dec"),
}
MANAGED_SET_KEYS = {
    "annotate.mode",
    "local_ot.method",
    "io.save_outputs",
    "runtime.seed",
}
IST_MANAGED_SET_KEYS = {
    "sc.select_ct",
    "columns.cell_type_col",
    "columns.sub_cell_type_col",
}


def _copy_value(value):
    return value.copy() if hasattr(value, "copy") else copy.deepcopy(value)


def _cluster_labels(adata: AnnData, cluster_col: str, source: str) -> np.ndarray:
    if cluster_col not in adata.obs:
        raise KeyError(f"{source} is missing required obs column {cluster_col!r}")
    labels = adata.obs[cluster_col]
    if labels.isna().any():
        raise ValueError(f"{source} contains null {cluster_col!r} labels")
    return labels.to_numpy(dtype=object)


def _cluster_key(label) -> tuple[type, object]:
    """Keep type identity so values such as 1, True, and '1' stay distinct."""
    return type(label), label


def _cluster_keys(labels: np.ndarray) -> list[tuple[type, object]]:
    return [_cluster_key(label) for label in labels]


def _matching_indices(keys: list[tuple[type, object]], cluster) -> np.ndarray:
    return np.fromiter(
        (index for index, key in enumerate(keys) if key == cluster),
        dtype=np.int64,
    )


def _cluster_set_mismatch_message(
    spatial_labels: np.ndarray,
    expr_labels: np.ndarray,
) -> str | None:
    spatial_set = set(_cluster_keys(spatial_labels))
    expr_set = set(_cluster_keys(expr_labels))
    if spatial_set == expr_set:
        return None
    sort_key = lambda item: (item[0].__name__, repr(item[1]))
    spatial_only = sorted(spatial_set - expr_set, key=sort_key)
    expr_only = sorted(expr_set - spatial_set, key=sort_key)
    return (
        "iST SVC cluster sets do not match exactly: "
        f"spatial_only={spatial_only} (n={len(spatial_only)}), "
        f"expr_only={expr_only} (n={len(expr_only)})"
    )


def _mean_rows_by_cluster(matrix, labels, clusters):
    rows = []
    if sparse.issparse(matrix):
        matrix = matrix.tocsr()
        for cluster in clusters:
            mask = _matching_indices(labels, cluster)
            rows.append(matrix[mask].sum(axis=0) / float(mask.size))
        return sparse.vstack([sparse.csr_matrix(row) for row in rows], format="csr")

    dense = np.asarray(matrix)
    return np.vstack(
        [dense[_matching_indices(labels, cluster)].mean(axis=0) for cluster in clusters]
    )


def merge_ist_svc(
    spatial_adata: AnnData,
    expr_adata: AnnData,
    *,
    mode: str = "mean",
    seed: int = 42,
    cluster_col: str = "SVC_cluster",
) -> AnnData:
    """Map expression rows onto spatial rows using an exact cluster contract."""
    if mode not in {"mean", "random"}:
        raise ValueError("iST mapping mode must be one of ['mean', 'random']")
    if not expr_adata.var_names.is_unique:
        duplicates = expr_adata.var_names[expr_adata.var_names.duplicated()].unique()
        raise ValueError(
            "expression SVC contains duplicate gene names: "
            f"{duplicates[:10].tolist()}"
        )

    spatial_labels = _cluster_labels(spatial_adata, cluster_col, "spatial SVC")
    expr_labels = _cluster_labels(expr_adata, cluster_col, "expression SVC")
    mismatch = _cluster_set_mismatch_message(spatial_labels, expr_labels)
    if mismatch:
        raise ValueError(mismatch)

    spatial_keys = _cluster_keys(spatial_labels)
    expr_keys = _cluster_keys(expr_labels)
    clusters = sorted(
        set(expr_keys), key=lambda item: (item[0].__name__, repr(item[1]))
    )
    if mode == "mean":
        cluster_means = _mean_rows_by_cluster(expr_adata.X, expr_keys, clusters)
        cluster_index = {cluster: index for index, cluster in enumerate(clusters)}
        X = cluster_means[[cluster_index[key] for key in spatial_keys]]
    else:
        rng = np.random.default_rng(seed)
        candidates = {
            cluster: _matching_indices(expr_keys, cluster) for cluster in clusters
        }
        selected = np.fromiter(
            (rng.choice(candidates[key]) for key in spatial_keys),
            dtype=np.int64,
            count=spatial_adata.n_obs,
        )
        X = expr_adata.X[selected].copy()

    values = X.data if sparse.issparse(X) else np.asarray(X)
    if not np.all(np.isfinite(values)):
        raise ValueError("mapped iST expression contains non-finite values")

    merged = AnnData(
        X=X,
        obs=spatial_adata.obs.copy(),
        var=expr_adata.var.copy(),
        uns=copy.deepcopy(spatial_adata.uns),
    )
    merged.obs_names = spatial_adata.obs_names.copy()
    merged.var_names = expr_adata.var_names.copy()
    for key, value in spatial_adata.obsm.items():
        merged.obsm[key] = _copy_value(value)
    for key, value in spatial_adata.obsp.items():
        merged.obsp[key] = _copy_value(value)
    for key, value in expr_adata.varm.items():
        merged.varm[key] = _copy_value(value)
    for key, value in expr_adata.varp.items():
        merged.varp[key] = _copy_value(value)

    merged.uns["revise_reconstruction"] = {
        "platform": "iST",
        "mapping_mode": mode,
        "mapping_seed": int(seed),
        "cluster_col": cluster_col,
        "spatial_n_obs": int(spatial_adata.n_obs),
        "expression_n_obs": int(expr_adata.n_obs),
        "n_vars": int(expr_adata.n_vars),
        "cluster_set_match": True,
    }
    return merged


def _override_keys(overrides: Iterable[str]) -> set[str]:
    return {
        item.split("=", 1)[0].strip()
        for item in overrides
        if "=" in item and item.split("=", 1)[0].strip()
    }


def _build_set_overrides(args: argparse.Namespace) -> list[str]:
    managed = set(MANAGED_SET_KEYS)
    values = [
        f"annotate.mode={args.ot_method}",
        f"local_ot.method={args.ot_method}",
        "io.save_outputs=false",
    ]
    if args.platform == "iST":
        managed.update(IST_MANAGED_SET_KEYS)
        values.extend(
            [
                f"sc.select_ct={args.select_ct}",
                f"columns.cell_type_col={args.cell_type_col}",
                f"columns.sub_cell_type_col={args.sub_cell_type_col}",
            ]
        )
    user_keys = _override_keys(args.set_overrides)
    conflicts = sorted(
        user_key
        for user_key in user_keys
        if any(
            user_key == managed_key
            or user_key.startswith(f"{managed_key}.")
            or managed_key.startswith(f"{user_key}.")
            for managed_key in managed
        )
    )
    if conflicts:
        raise ValueError(
            "Conflicting high-level CLI option and --set override for: "
            + ", ".join(conflicts)
        )
    return values + list(args.set_overrides)


def reconstruct(args: argparse.Namespace) -> tuple[AnnData, Path, dict]:
    profile, confounding, output_key = ROUTES[args.platform]
    pipeline = REVISEPipeline(config_path=args.config)
    svc = pipeline.run(
        profile=profile,
        runtime_overrides={
            "platform": args.platform,
            "confounding": confounding,
            "seed": args.seed,
        },
        io_overrides={
            "data_root": args.data_root,
            "output_root": args.output_root,
            "sample_name": args.sample_name,
            "st_file": args.st_file,
            "sc_ref_file": args.sc_ref_file,
            "patient_key": args.patient_key,
            "spot_size": args.spot_size,
        },
        set_overrides=_build_set_overrides(args),
    )
    outputs = dict(svc.artifacts.get("outputs", {}))

    if args.platform == "iST":
        required = {"sc_svc_spatial", "sc_svc_expr"}
        missing = sorted(required - outputs.keys())
        if missing:
            raise RuntimeError(
                f"iST pipeline did not return required outputs {missing}; "
                f"available={sorted(outputs)}"
            )
        result = merge_ist_svc(
            outputs["sc_svc_spatial"],
            outputs["sc_svc_expr"],
            mode=args.ist_mapping,
            seed=args.seed,
        )
    else:
        if output_key not in outputs:
            raise RuntimeError(
                f"{args.platform} pipeline did not return required output {output_key!r}; "
                f"available={sorted(outputs)}"
            )
        result = outputs[output_key].copy()
        result.uns["revise_reconstruction"] = {
            "platform": args.platform,
            "ot_method": args.ot_method,
            "seed": int(args.seed),
        }

    provenance = result.uns.setdefault("revise_reconstruction", {})
    provenance.update(
        {
            "ot_method": args.ot_method,
            "profile": profile,
            "run_dir": svc.provenance.get("run_dir"),
        }
    )
    output_dir = Path(args.output_root) / args.sample_name
    output_dir.mkdir(parents=True, exist_ok=True)
    output_path = output_dir / f"{args.platform}-SVC.h5ad"
    result.write_h5ad(output_path)
    return result, output_path, svc.summary()


def get_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Reconstruct one hST-, iST-, or sST-SVC through revise-svc"
    )
    parser.add_argument("--platform", required=True, choices=list(ROUTES))
    parser.add_argument("--sample-name", required=True)
    parser.add_argument("--st-file", required=True)
    parser.add_argument("--sc-ref-file", required=True)
    parser.add_argument("--data-root", required=True)
    parser.add_argument("--output-root", default="output/reconstruct")
    parser.add_argument("--config", default="revise/revise.yaml")
    parser.add_argument("--ot-method", choices=["pot", "tacco"], default="pot")
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--patient-key", default="Patient")
    parser.add_argument("--spot-size", type=int, default=50)
    parser.add_argument("--select-ct", default="all")
    parser.add_argument("--cell-type-col", default="Level1")
    parser.add_argument("--sub-cell-type-col", default="Level2")
    parser.add_argument("--ist-mapping", choices=["mean", "random"], default="mean")
    parser.add_argument(
        "--set",
        dest="set_overrides",
        action="append",
        default=[],
        metavar="KEY=VALUE",
    )
    return parser.parse_args()


def main() -> None:
    args = get_args()
    result, output_path, pipeline_summary = reconstruct(args)
    print(
        json.dumps(
            {
                "platform": args.platform,
                "output": str(output_path),
                "shape": list(result.shape),
                "pipeline": pipeline_summary,
            },
            indent=2,
            ensure_ascii=False,
        )
    )


if __name__ == "__main__":
    main()
