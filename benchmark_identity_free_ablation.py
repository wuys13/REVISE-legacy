#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
import os
import traceback
from contextlib import contextmanager
from pathlib import Path
from typing import Dict, Iterable, List

import numpy as np
import ot
import pandas as pd
import scanpy as sc
import scanpy.preprocessing._utils as scanpy_preprocess_utils
import scipy
from scipy import sparse
from scipy.stats import pearsonr
from tqdm import tqdm

from revise.analysis.metrics import compute_metric
from revise.backend.ops.topology import get_adjacency_graph
from revise.backend.runners.sc_svc_impute_benchmark import ScSVCImpute
from revise.backend.runners.sc_svc_sr_benchmark import ScSVCSr
from revise.backend.runners.sp_svc_benchmark import SpSVC
from revise.config.runner_conf import BenchmarkImputeConf
from revise.config.runner_conf import BenchmarkSegConf
from revise.config.runner_conf import BenchmarkSrConf
from revise.io import REVISEInputService
from revise.utils import benchmark_case_leaf
from revise.utils import set_global_seed
from revise.utils.logging import build_run_logger
from revise.utils.sst_input import ensure_all_cells_in_spot


IDENTITY_FREE_LABEL = "__all__"
SEG_METHODS = ["seg_1", "seg_2", "seg_3", "seg_4"]
BIN2CELL_METHODS = ["bin2cell"]
BATCH_NUMS = [1, 2, 3, 4]
SPOT_SIZES = [20, 50, 100, 200]
IDENTITY_METADATA_COLUMNS = {
    "clusters",
    "true_cell_type",
    "match",
    "graphagg_confidence",
    "graphagg_anchor",
    "graphagg_alpha_weight",
}
IDENTITY_OBSM_KEYS = {"Level1", "PD_of_ST_unit"}
NO_PM_ON_CELL_SENTINEL = "__identity_free_no_pm_on_cell__.csv"

OUTPUT_FILENAMES = {
    "sp_svc": "sp_SVC.h5ad",
    "sc_svc_dec": "sc_SVC.h5ad",
    "sc_svc_dec_graphagg": "sc_SVC_graphagg.h5ad",
    "sc_svc_impute_all_panel": "sc_SVC_impute_all_panel.h5ad",
    "sc_svc_impute_in_panel": "sc_SVC_impute_in_panel.h5ad",
    "sc_svc_impute_identity_free": "sc_SVC_impute_identity_free.h5ad",
}


def get_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        "Run strict identity-free ablations without modifying the REVISE main framework."
    )
    parser.add_argument(
        "--benchmark-group",
        choices=[
            "all",
            "segmentation_bin2cell",
            "batch_effect_spot_size",
            "gene_panel_gene_dropout",
        ],
        default="all",
        help="Benchmark family to run.",
    )
    parser.add_argument(
        "--confoundings",
        default=None,
        help=(
            "Optional comma-separated subset from segmentation,bin2cell,batch_effect,"
            "spot_size,gene_panel,gene_dropout. This only filters runs within the selected group."
        ),
    )
    parser.add_argument("--data-root", required=True, type=str, help="Benchmark data root path.")
    parser.add_argument(
        "--dataset-task",
        default=None,
        type=str,
        help="Optional dataset task subdirectory under data-root.",
    )
    parser.add_argument("--sample-name", required=True, type=str, help="Sample name, e.g. P2CRC/cut_part1.")
    parser.add_argument(
        "--output-root",
        default="results_identity_free_ablation",
        type=str,
        help="Output root used only by this standalone ablation script.",
    )
    parser.add_argument("--st-file", type=str, help="Optional ST file override.")
    parser.add_argument("--gt-svc-file", type=str, help="Optional ground-truth file override.")
    parser.add_argument("--sc-ref-file", type=str, help="Optional single-cell reference file override.")
    parser.add_argument("--sample-size", type=int, default=None, help="Optional obs-level smoke-test sample size.")
    parser.add_argument("--seed", type=int, default=42, help="Random seed for deterministic helper behavior.")
    parser.add_argument(
        "--input-format",
        choices=["h5ad", "spatialdata", "auto"],
        default="h5ad",
        help="Input format forwarded to REVISEInputService.",
    )
    parser.add_argument(
        "--seg-methods",
        default=",".join(SEG_METHODS),
        help="Comma-separated segmentation methods for segmentation runs.",
    )
    parser.add_argument(
        "--spot-sizes",
        default=",".join(str(x) for x in SPOT_SIZES),
        help="Comma-separated spot sizes for SR runs.",
    )
    parser.add_argument(
        "--batch-nums",
        default=",".join(str(x) for x in BATCH_NUMS),
        help="Comma-separated batch-effect reference settings.",
    )
    parser.add_argument(
        "--sr-normalize-spots",
        action="store_true",
        help="Normalize spot-level input to 1e4 before uniform spot-to-cell distribution.",
    )
    parser.add_argument(
        "--sr-normalize-output",
        action="store_true",
        help="Normalize SR ablation cell outputs to 1e4 before saving. Metrics normalize internally either way.",
    )
    parser.add_argument(
        "--allow-impute-cache",
        action="store_true",
        help=(
            "Allow REVISE_GENE_COMPARE_CACHE for imputation. By default the script disables it "
            "because cached subclusters may contain cell-type partitions from full REVISE runs."
        ),
    )
    parser.add_argument(
        "--impute-max-subclusters",
        type=int,
        default=50,
        help=(
            "Deprecated no-op retained for old commands. Identity-free imputation now uses "
            "the main all-panel graph/Leiden subcluster path."
        ),
    )
    parser.add_argument(
        "--no-save-outputs",
        action="store_true",
        help="Compute metrics but do not write reconstructed h5ad outputs.",
    )
    return parser.parse_args()


def _parse_int_list(raw: str) -> List[int]:
    return [int(x.strip()) for x in str(raw).split(",") if x.strip()]


def _parse_str_list(raw: str) -> List[str]:
    return [x.strip() for x in str(raw).split(",") if x.strip()]


def _safe_name(value: str) -> str:
    return str(value).replace("/", "_").replace(" ", "_").replace(":", "_")


def _data_root(args: argparse.Namespace, confounding: str) -> str:
    if args.dataset_task:
        return str(Path(args.data_root) / args.dataset_task)
    base = Path(args.data_root)
    # Support both conventions:
    #   1) --data-root raw_data/Sim2Real-ST, where each confounding is a child dir.
    #   2) --data-root raw_data/Sim2Real-ST/segmentation, already at task root.
    if (base / args.sample_name).exists():
        return str(base)
    return str(base / confounding)


def _output_root(args: argparse.Namespace, confounding: str) -> str:
    root = Path(args.output_root)
    if args.dataset_task:
        root = root / args.dataset_task
    return str(root / confounding)


def _input_service(args: argparse.Namespace, logger) -> REVISEInputService:
    return REVISEInputService(io_config={"input_format": args.input_format}, logger=logger)


class _NoPmOnCellConfig:
    def __init__(self, base_conf):
        self._base_conf = base_conf

    @property
    def pm_on_cell_file(self) -> str:
        return NO_PM_ON_CELL_SENTINEL

    def __getattr__(self, name: str):
        return getattr(self._base_conf, name)


def _to_dense(X) -> np.ndarray:
    if sparse.issparse(X):
        return X.toarray()
    return np.asarray(X)


def _to_csr(X):
    if sparse.issparse(X):
        return X.tocsr()
    return sparse.csr_matrix(X)


def _subset_pair_by_obs(adata_st, adata_real, sample_size: int | None, seed: int):
    if sample_size is None or sample_size <= 0 or sample_size >= adata_st.n_obs:
        return adata_st, adata_real
    rng = np.random.RandomState(seed)
    keep = rng.choice(adata_st.obs_names.to_numpy(), size=int(sample_size), replace=False)
    common = pd.Index(keep).intersection(adata_real.obs_names)
    return adata_st[common, :].copy(), adata_real[common, :].copy()


def _subset_sr_by_spots(adata_st, adata_real, sample_size: int | None, seed: int):
    if sample_size is None or sample_size <= 0 or sample_size >= adata_st.n_obs:
        return adata_st, adata_real
    rng = np.random.RandomState(seed)
    keep = rng.choice(adata_st.obs_names.to_numpy(), size=int(sample_size), replace=False)
    adata_st = adata_st[keep, :].copy()
    mapping = adata_st.uns.get("all_cells_in_spot", {})
    keep_cells: List[str] = []
    for spot in adata_st.obs_names.astype(str):
        keep_cells.extend(mapping.get(str(spot), []))
    if keep_cells:
        common = pd.Index(np.asarray(keep_cells, dtype=str)).intersection(adata_real.obs_names)
        adata_real = adata_real[common, :].copy()
    return adata_st, adata_real


def _collapse_identity(adata, cell_type_col: str, confidence_col: str | None = None, *, drop_obsm: bool = True):
    adata = adata.copy()
    adata.obs[cell_type_col] = IDENTITY_FREE_LABEL
    if confidence_col:
        adata.obs[confidence_col] = np.nan
    for col in IDENTITY_METADATA_COLUMNS:
        if col in adata.obs and col != cell_type_col:
            del adata.obs[col]
    if drop_obsm:
        for key in {cell_type_col, *IDENTITY_OBSM_KEYS}:
            if key in adata.obsm:
                del adata.obsm[key]
    adata.uns["identity_free_ablation"] = {
        "enabled": True,
        "label": IDENTITY_FREE_LABEL,
        "global_anchoring": "skipped",
        "posterior_conditioning": "off",
        "cell_type_partition": "collapsed",
    }
    return adata


def _disable_posterior_conditioning(conf) -> None:
    conf.posterior_conditioning_enabled = False
    conf.posterior_conditioning_mode = "off"
    conf.posterior_conditioning_key = conf.cell_type_col
    conf.posterior_conditioning_beta = 1.0
    conf.posterior_conditioning_min_affinity = 0.05
    conf.posterior_conditioning_cost_strength = 0.0
    conf.posterior_conditioning_strict = False


def _ablation_meta(route: str, family: str, extra: Dict[str, object] | None = None) -> Dict[str, object]:
    meta: Dict[str, object] = {
        "mode": "identity_free_local_refinement",
        "route": route,
        "benchmark_family": family,
        "global_anchoring": "removed",
        "posterior_distribution": "removed",
        "cell_type_partition": "single technical group",
        "technical_label": IDENTITY_FREE_LABEL,
    }
    if extra:
        meta.update(extra)
    return meta


def _attach_meta(outputs: Dict[str, object], meta: Dict[str, object]) -> None:
    for adata in outputs.values():
        for col in IDENTITY_METADATA_COLUMNS:
            if col in adata.obs:
                del adata.obs[col]
        for key in IDENTITY_OBSM_KEYS:
            if key in adata.obsm:
                del adata.obsm[key]
        adata.uns["identity_free_ablation"] = dict(meta)


def _concat_or_copy(adatas: Iterable[object]):
    parts = [adata.copy() for adata in adatas if adata is not None and getattr(adata, "n_obs", 0) > 0]
    if not parts:
        return None
    if len(parts) == 1:
        return parts[0]
    return sc.concat(parts)


def _clear_self_candidate_edges(cross_adj, replace_names, candidate_names):
    """Remove exact self-candidate links when all cells serve as the pooled candidate set."""
    if cross_adj.shape[0] != cross_adj.shape[1]:
        return cross_adj
    replace_names = np.asarray(replace_names, dtype=str)
    candidate_names = np.asarray(candidate_names, dtype=str)
    if not np.array_equal(replace_names, candidate_names):
        return cross_adj
    cross_adj = cross_adj.tolil(copy=True)
    cross_adj.setdiag(0)
    cross_adj = cross_adj.tocsr()
    cross_adj.eliminate_zeros()
    return cross_adj


def _write_outputs(outputs: Dict[str, object], run_dir: Path, save_outputs: bool) -> Dict[str, str]:
    written: Dict[str, str] = {}
    if not save_outputs:
        return written
    for key, adata in outputs.items():
        canonical = run_dir / f"{key}.h5ad"
        adata.write_h5ad(canonical)
        written[key] = str(canonical)
        filename = OUTPUT_FILENAMES.get(key)
        if filename is not None:
            compat = run_dir / filename
            if compat != canonical:
                adata.write_h5ad(compat)
                written[f"{key}_compat"] = str(compat)
    return written


def _normalize_columns(data: np.ndarray) -> np.ndarray:
    min_vals = np.min(data, axis=0, keepdims=True)
    max_vals = np.max(data, axis=0, keepdims=True)
    ranges = max_vals - min_vals
    ranges[ranges == 0] = 1
    return (data - min_vals) / ranges


def _compute_metric_or_small_sample_fallback(gt, pred, logger):
    try:
        return compute_metric(gt, pred, logger, adata_process=False, gene_list=None, normalize=True)
    except ValueError as exc:
        if "win_size exceeds image extent" not in str(exc):
            raise

    logger.warning(
        "SSIM skipped because the smoke-test sample is smaller than skimage's default window; "
        "PCC/MSE/NRMSE are still computed and SSIM is written as NaN."
    )
    gt = gt.copy()
    pred = pred.copy()
    sc.pp.normalize_total(gt, target_sum=1e4)
    sc.pp.normalize_total(pred, target_sum=1e4)
    overlap_genes = list(gt.var_names.intersection(pred.var_names))
    if not overlap_genes:
        raise ValueError("No overlap genes between ground-truth and prediction adatas.")
    gt = gt[:, overlap_genes]
    pred = pred[:, overlap_genes]

    x_gt = _normalize_columns(_to_dense(gt.X).astype(np.float64, copy=False))
    x_pred = _normalize_columns(_to_dense(pred.X).astype(np.float64, copy=False))

    rows = []
    for i, gene in enumerate(overlap_genes):
        expr_gt = x_gt[:, i]
        expr_pred = x_pred[:, i]
        pcc, _ = pearsonr(expr_gt, expr_pred)
        mse = float(np.mean((expr_gt - expr_pred) ** 2))
        mean_gt = float(np.mean(expr_gt))
        nrmse = float(np.sqrt(mse) / mean_gt) if mean_gt != 0 else np.nan
        rows.append(
            {
                "Gene": gene,
                "PCC": pcc,
                "SSIM": np.nan,
                "MSE": mse,
                "NRMSE": nrmse,
            }
        )
    return pd.DataFrame(rows)


def _compute_metrics(outputs: Dict[str, object], real_adata, run_dir: Path, logger, primary_key: str | None):
    metrics_dir = run_dir / "metrics"
    metrics_dir.mkdir(parents=True, exist_ok=True)
    summaries: Dict[str, Dict[str, float]] = {}
    primary_metrics = None

    for key, adata in outputs.items():
        common = adata.obs.index.intersection(real_adata.obs.index)
        if common.empty:
            logger.warning("[identity-free] no shared obs for %s; metrics skipped", key)
            continue
        pred = adata[common, :].copy()
        gt = real_adata[common, :].copy()
        metrics_df = _compute_metric_or_small_sample_fallback(gt, pred, logger)
        metrics_path = metrics_dir / f"{key}_metrics_normalized.csv"
        metrics_df.to_csv(metrics_path)
        summaries[key] = {}
        for metric in ("PCC", "SSIM", "MSE"):
            if metric not in metrics_df:
                continue
            mean_value = float(np.nanmean(metrics_df[metric].to_numpy(dtype=float)))
            summaries[key][metric] = mean_value if np.isfinite(mean_value) else None
        if key == primary_key:
            primary_metrics = metrics_df

    if primary_metrics is None and summaries:
        first_key = next(iter(summaries))
        primary_file = metrics_dir / f"{first_key}_metrics_normalized.csv"
        primary_metrics = pd.read_csv(primary_file, index_col=0)
    if primary_metrics is not None:
        primary_metrics.to_csv(run_dir / "metrics_normalized.csv")

    summary_path = metrics_dir / "metrics_summary.json"
    summary_path.write_text(json.dumps(summaries, ensure_ascii=False, indent=2, allow_nan=False), encoding="utf-8")
    return summaries


def _finish_case(
    *,
    outputs: Dict[str, object],
    real_adata,
    run_dir: Path,
    logger,
    primary_key: str | None,
    meta: Dict[str, object],
    save_outputs: bool,
) -> Dict[str, object]:
    _attach_meta(outputs, meta)
    output_paths = _write_outputs(outputs, run_dir, save_outputs=save_outputs)
    metric_summary = _compute_metrics(outputs, real_adata, run_dir, logger, primary_key=primary_key)
    report = {
        "ok": True,
        "run_dir": str(run_dir),
        "primary_key": primary_key,
        "output_paths": output_paths,
        "metrics": metric_summary,
        "ablation": meta,
    }
    (run_dir / "identity_free_ablation_report.json").write_text(
        json.dumps(report, ensure_ascii=False, indent=2, allow_nan=False),
        encoding="utf-8",
    )
    return report


def _seg_conf(args: argparse.Namespace, confounding: str, seg_method: str) -> BenchmarkSegConf:
    io_cfg = {
        "seg_method": seg_method,
        "sc_ref_file": args.sc_ref_file or "real_sc_ref.h5ad",
    }
    route_key = f"sim2real:{confounding}"
    return BenchmarkSegConf(
        sample_name=args.sample_name,
        raw_data_path=_data_root(args, confounding),
        result_root_path=_output_root(args, confounding),
        cell_type_col="Level1",
        confidence_col="Confidence",
        unknown_key="Unknown",
        st_file=args.st_file or "xenium_spot.h5ad",
        gt_svc_file=args.gt_svc_file or "selected_xenium.h5ad",
        sc_ref_file=args.sc_ref_file or "real_sc_ref.h5ad",
        seg_method=seg_method,
        annotate_mode="identity_free_skipped",
        case_subdir=benchmark_case_leaf(route_key, io_cfg),
        rec_graph_n_neighbors=50,
        rec_graph_exp_neighbor_num=30,
        rec_graph_spatial_neighbor_num=30,
        rec_graph_method="joint",
        rec_graph_alpha=0.8,
        rec_pot_reg=1.0,
        rec_pot_reg_m=0.0,
        rec_pot_reg_type="kl",
        rec_alpha=1.0,
    )


def _sr_conf(args: argparse.Namespace, confounding: str, spot_size: int, sc_ref_file: str) -> BenchmarkSrConf:
    io_cfg = {
        "spot_size": spot_size,
        "sc_ref_file": sc_ref_file,
    }
    route_key = f"sim2real:{confounding}"
    conf = BenchmarkSrConf(
        sample_name=args.sample_name,
        raw_data_path=_data_root(args, confounding),
        result_root_path=_output_root(args, confounding),
        cell_type_col="Level1",
        confidence_col="Confidence",
        unknown_key="Unknown",
        st_file=args.st_file or "xenium_spot.h5ad",
        gt_svc_file=args.gt_svc_file or "selected_xenium.h5ad",
        sc_ref_file=sc_ref_file,
        spot_size=int(spot_size),
        annotate_mode="identity_free_skipped",
        case_subdir=benchmark_case_leaf(route_key, io_cfg),
        svc_completeness=True,
        rec_graph_n_neighbors=20,
        rec_graph_exp_neighbor_num=10,
        rec_graph_spatial_neighbor_num=20,
        rec_graph_method="joint",
        rec_graph_alpha=0.2,
        rec_pot_reg=0.05,
        rec_pot_reg_m=1.0,
        rec_pot_reg_type="kl",
        rec_alpha=1.0,
        rec_graph_agg_enabled=True,
        rec_graph_agg_low_conf_only=False,
        rec_graph_agg_anchor_only=False,
        rec_graph_agg_conf_weighted_alpha=False,
        rec_graph_agg_confidence_mode="off",
    )
    return conf


def _impute_conf(args: argparse.Namespace, confounding: str) -> BenchmarkImputeConf:
    return BenchmarkImputeConf(
        sample_name=args.sample_name,
        raw_data_path=_data_root(args, confounding),
        result_root_path=_output_root(args, confounding),
        cell_type_col="Level1",
        confidence_col="Confidence",
        unknown_key="Unknown",
        st_file=args.st_file or "selected_xenium.h5ad",
        gt_svc_file=args.gt_svc_file or "selected_xenium.h5ad",
        sc_ref_file=args.sc_ref_file or "real_sc_ref.h5ad",
        annotate_mode="identity_free_skipped",
        case_subdir=None,
        prep_min_cells=30,
        prep_min_counts=60,
        rec_graph_n_neighbors=15,
        rec_impute_pot_reg=5.0,
        rec_impute_pot_reg_m=0.0,
        rec_impute_pot_reg_type="kl",
        rec_merge_subcluster_method="mean",
        rec_subcluster_resolution=3,
        rec_in_panel_subcluster_resolution=None,
        rec_impute_prune_flag=True,
        rec_impute_n_neighbors=1,
        rec_impute_method="mean",
    )


def _run_segmentation_like(args: argparse.Namespace, confounding: str, seg_method: str) -> Dict[str, object]:
    conf = _seg_conf(args, confounding, seg_method)
    _disable_posterior_conditioning(conf)
    run_dir = Path(conf.result_dir)
    logger = build_run_logger(f"identity_free_{confounding}_{_safe_name(args.sample_name)}_{seg_method}", run_dir)
    service = _input_service(args, logger)

    adata_st = service.read_st_adata(conf.st_file_path)
    adata_real = service.read_real_adata(conf.gt_svc_file_path)
    adata_sc = service.read_sc_ref_adata(conf.sc_ref_file_path)
    adata_st, adata_real = _subset_pair_by_obs(adata_st, adata_real, args.sample_size, args.seed)
    adata_st = _collapse_identity(adata_st, conf.cell_type_col, conf.confidence_col)
    adata_sc = _collapse_identity(adata_sc, conf.cell_type_col, conf.confidence_col)

    runner = SpSVC(adata_st, adata_sc, conf, adata_real, logger)
    _run_identity_free_sp(runner)
    meta = _ablation_meta(
        route=confounding,
        family="segmentation_bin2cell",
        extra={
            "seg_method": seg_method,
            "implementation": (
                "all ST units are reconstructed; the pooled all-cell set is used as the "
                "candidate pool with exact self-candidate links removed"
            ),
        },
    )
    return _finish_case(
        outputs=dict(runner.svc),
        real_adata=adata_real,
        run_dir=run_dir,
        logger=logger,
        primary_key="sp_svc",
        meta=meta,
        save_outputs=not args.no_save_outputs,
    )


def _run_identity_free_sp(runner: SpSVC) -> None:
    """Identity-free variant of sp-SVC local OT smoothing.

    Without global-anchoring confidence there is no defensible way to decide
    which ST units should be left unchanged, so every unit is reconstructed.
    The same pooled group is used as the candidate set, with exact self-links
    removed from the replace-to-candidate graph.
    """
    if "no_effect" in runner.st_adata.obs.columns:
        runner.logger.info(
            "Ignoring pre-existing no_effect in identity-free segmentation/bin2cell ablation; "
            "all ST units are reconstructed."
        )
    if "seg_error" in runner.st_adata.obs.columns:
        runner.logger.info(
            "Ignoring seg_error labels in identity-free segmentation/bin2cell ablation; "
            "without confidence, no ST unit is treated as no_effect."
        )
    runner.st_adata.obs["no_effect"] = False

    cell_type_adata_list = []
    for cell_type in tqdm(
        runner.st_adata.obs[runner.config.cell_type_col].unique().tolist(),
        desc="Identity-free reconstructing",
    ):
        svc_adata_cell_type = runner.st_adata[runner.st_adata.obs[runner.config.cell_type_col] == cell_type]
        svc_replace_adata = svc_adata_cell_type.copy()
        svc_candidate_adata = svc_adata_cell_type.copy()
        if svc_replace_adata.shape[0] == 0:
            runner.logger.info("cell type: %s has no replace cells, skip OT smoothing", cell_type)
            continue
        if svc_replace_adata.shape[0] < 50:
            runner.logger.info("cell type: %s has too few spots, skip OT smoothing", cell_type)
            svc_replace_adata.layers["ot_smooth"] = svc_replace_adata.X.copy()
            cell_type_adata_list.append(svc_replace_adata)
            continue
        if svc_candidate_adata.shape[0] == 0:
            runner.logger.info("cell type: %s has no candidate cells, skip OT smoothing", cell_type)
            svc_replace_adata.layers["ot_smooth"] = svc_replace_adata.X.copy()
            cell_type_adata_list.append(svc_replace_adata)
            continue

        n_recon = svc_replace_adata.shape[0]
        n_cand = svc_candidate_adata.shape[0]
        if np.array_equal(
            np.asarray(svc_replace_adata.obs_names, dtype=str),
            np.asarray(svc_candidate_adata.obs_names, dtype=str),
        ):
            adjacent_matrix_all = get_adjacency_graph(
                svc_candidate_adata,
                data_type="sc",
                neighbors_method=runner.config.rec_graph_method,
                alpha=runner.config.rec_graph_alpha,
                gene_neighbor_num=runner.config.rec_graph_exp_neighbor_num,
                spatial_neighbor_num=runner.config.rec_graph_spatial_neighbor_num,
            )
            cross_adj = adjacent_matrix_all.tocsr()
        else:
            svc_ordered = sc.concat([svc_replace_adata, svc_candidate_adata])
            adjacent_matrix_all = get_adjacency_graph(
                svc_ordered,
                data_type="sc",
                neighbors_method=runner.config.rec_graph_method,
                alpha=runner.config.rec_graph_alpha,
                gene_neighbor_num=runner.config.rec_graph_exp_neighbor_num,
                spatial_neighbor_num=runner.config.rec_graph_spatial_neighbor_num,
            )
            cross_adj = adjacent_matrix_all[:n_recon, n_recon:n_recon + n_cand].tocsr()
        cross_adj = _clear_self_candidate_edges(
            cross_adj,
            svc_replace_adata.obs_names,
            svc_candidate_adata.obs_names,
        )
        svc_replace_adata.obsm["cross_connectivities"] = cross_adj

        K = int(runner.config.rec_graph_n_neighbors)
        cost_matrix = np.zeros((n_recon, K), dtype=svc_replace_adata.X.dtype)
        neighbor_idx_matrix = np.zeros((n_recon, K), dtype=np.int32)

        nu_slots = np.zeros(K, dtype=svc_replace_adata.X.dtype)
        cand_X_csr = _to_csr(svc_candidate_adata.X)
        recon_X_csr = _to_csr(svc_replace_adata.X)

        for i in tqdm(range(n_recon), desc="Identity-free topK expression"):
            row = cross_adj.getrow(i).toarray().ravel()
            if np.count_nonzero(row) == 0:
                continue
            take = min(K, row.size)
            idx = np.argpartition(-row, kth=take - 1)[:take]
            idx = idx[np.argsort(-row[idx])]
            cost_matrix[i, :take] = row[idx].copy()
            neighbor_idx_matrix[i, :take] = idx.astype(np.int32)

            slot_expr = cand_X_csr[idx].toarray().mean(axis=1).ravel()
            nu_slots[:take] += slot_expr

        mu = np.ravel(recon_X_csr.mean(axis=1))
        nu = nu_slots

        cost_matrix = np.asarray(cost_matrix, dtype=np.float64)
        valid_neighbor_mask = cost_matrix > 0
        cm_max = float(np.nanmax(cost_matrix)) if cost_matrix.size else 1.0
        if not np.isfinite(cm_max) or cm_max <= 0:
            cm_max = 1.0

        T_transform = ot.unbalanced.sinkhorn_unbalanced(
            nu,
            mu,
            cost_matrix.T / cm_max,
            reg=runner.config.rec_pot_reg,
            reg_m=runner.config.rec_pot_reg_m,
            reg_type=runner.config.rec_pot_reg_type,
            verbose=True,
            numItermax=5000,
        )
        alpha = float(runner.config.rec_alpha)
        smoothed = scipy.sparse.lil_matrix(recon_X_csr.shape, dtype=recon_X_csr.dtype)

        for i in range(n_recon):
            idx = neighbor_idx_matrix[i]
            valid_mask = valid_neighbor_mask[i]
            if not np.any(valid_mask):
                smoothed[i] = recon_X_csr.getrow(i)
                continue

            idx = idx[valid_mask]
            w = T_transform[valid_mask, i]
            w_sum = w.sum()
            if w_sum > 0:
                w = w / w_sum

            neigh_expr = cand_X_csr[idx]
            weighted = neigh_expr.T @ w
            weighted = np.asarray(weighted).ravel()

            base = recon_X_csr.getrow(i).toarray().ravel()
            new_vec = (1.0 - alpha) * base + alpha * weighted
            smoothed[i] = scipy.sparse.csr_matrix(new_vec)

        svc_replace_adata.layers["ot_smooth"] = smoothed.tocsr().copy()
        cell_type_adata_list.append(svc_replace_adata)

    svc_recon_adata = _concat_or_copy(cell_type_adata_list)
    svc_no_effect = runner.st_adata[runner.st_adata.obs["no_effect"]].copy()
    final_parts = []
    if svc_recon_adata is not None:
        svc_recon_adata.X = svc_recon_adata.layers["ot_smooth"].copy()
        final_parts.append(svc_recon_adata)
    if svc_no_effect.n_obs > 0:
        final_parts.append(svc_no_effect)
    out = _concat_or_copy(final_parts)
    if out is None:
        raise ValueError("identity-free sp-SVC produced no output cells")
    runner.svc["sp_svc"] = out


def _batch_spec(batch_num: int) -> tuple[str, str]:
    if batch_num == 1:
        return "selected_xenium.h5ad", "selected_xenium.h5ad"
    if batch_num == 2:
        return "selected_xenium.h5ad", "real_sc_ref_part.h5ad"
    if batch_num == 3:
        return "selected_xenium.h5ad", "real_sc_ref_all.h5ad"
    if batch_num == 4:
        return "selected_xenium.h5ad", "real_sc_ref_others.h5ad"
    raise ValueError(f"Unsupported batch_num={batch_num}")


def _discover_spot_sizes(args: argparse.Namespace, st_file: str) -> List[int]:
    sample_root = Path(_data_root(args, "batch_effect")) / args.sample_name
    requested = _parse_int_list(args.spot_sizes)
    sizes: List[int] = []
    for spot_dir in sorted(sample_root.glob("spot_*")):
        if not spot_dir.is_dir():
            continue
        suffix = spot_dir.name.removeprefix("spot_")
        if suffix.isdigit() and (spot_dir / st_file).exists():
            sizes.append(int(suffix))
    if not sizes:
        return requested
    available = sorted(set(sizes))
    selected = [spot_size for spot_size in requested if spot_size in available]
    if not selected:
        raise ValueError(
            f"None of the requested spot sizes {requested} exist under {sample_root}; "
            f"available spot sizes are {available}."
        )
    return selected


def _run_identity_free_sr(runner: ScSVCSr, *, normalize_spots: bool, normalize_output: bool) -> None:
    overlap_genes = list(runner.st_adata.var_names.intersection(runner.sc_ref_adata.var_names))
    if not overlap_genes:
        raise ValueError("st_adata and sc_ref_adata have no overlapping genes")

    st_common = runner.st_adata[:, overlap_genes].copy()
    if normalize_spots:
        sc.pp.normalize_total(st_common, target_sum=1e4)

    X_spot = _to_dense(st_common.X).astype(np.float64, copy=False)
    svc_obs = runner.svc_obs.copy()
    svc_obs["spot_name"] = svc_obs["spot_name"].astype(str)
    svc_obs["cell_id"] = svc_obs["cell_id"].astype(str)
    svc_obs["cell_type"] = IDENTITY_FREE_LABEL
    for col in IDENTITY_METADATA_COLUMNS:
        if col in svc_obs and col != "cell_type":
            del svc_obs[col]

    spot_to_idx = {str(spot): i for i, spot in enumerate(st_common.obs_names.astype(str))}
    missing = sorted(set(svc_obs["spot_name"]) - set(spot_to_idx))
    if missing:
        raise KeyError(f"SVC observations contain spots absent from st_adata: {missing[:5]}")

    cells_per_spot = svc_obs.groupby("spot_name")["cell_id"].count()
    spot_indices = np.array([spot_to_idx[spot] for spot in svc_obs["spot_name"]], dtype=np.int64)
    denom = cells_per_spot.reindex(svc_obs["spot_name"]).to_numpy(dtype=np.float64)
    denom = np.maximum(denom, 1.0)
    SVC_X = X_spot[spot_indices] / denom[:, None]

    runner.svc_obs = svc_obs
    runner.svc["sc_svc_dec"] = runner._build_svc_adata(SVC_X, st_common.var_names)
    runner.svc["sc_svc_dec"].uns["sr_allocation"] = {
        "operator": "identity_free_uniform_spot_mass_distribution",
        "formula": "cell_expression = spot_expression / number_of_virtual_cells_in_spot",
        "normalize_spots_before_distribution": bool(normalize_spots),
        "normalize_output_before_save": bool(normalize_output),
    }

    if bool(getattr(runner.config, "rec_graph_agg_enabled", False)):
        SVC_X_graphagg = runner._apply_graph_aggregation(SVC_X)
        if normalize_output:
            row_sums = np.sum(SVC_X_graphagg, axis=1, keepdims=True)
            SVC_X_graphagg = SVC_X_graphagg / np.maximum(row_sums, 1e-10) * 1e4
        runner.svc["sc_svc_dec_graphagg"] = runner._build_svc_adata(SVC_X_graphagg, st_common.var_names)
        runner.svc["sc_svc_dec_graphagg"].uns["graph_aggregation"] = dict(runner._build_graphagg_meta())
        runner.svc["sc_svc_dec_graphagg"].uns["sr_allocation"] = dict(
            runner.svc["sc_svc_dec"].uns["sr_allocation"]
        )

    if normalize_output:
        raw = runner.svc["sc_svc_dec"]
        raw_X = _to_dense(raw.X).astype(np.float64, copy=False)
        row_sums = np.sum(raw_X, axis=1, keepdims=True)
        raw.X = raw_X / np.maximum(row_sums, 1e-10) * 1e4


def _run_sr_case(
    args: argparse.Namespace,
    *,
    confounding: str,
    spot_size: int,
    gt_svc_file: str,
    sc_ref_file: str,
    tag_extra: str,
) -> Dict[str, object]:
    conf = _sr_conf(args, confounding, spot_size, args.sc_ref_file or sc_ref_file)
    if args.gt_svc_file:
        conf.gt_svc_file = args.gt_svc_file
    _disable_posterior_conditioning(conf)
    run_dir = Path(conf.result_dir)
    logger = build_run_logger(
        f"identity_free_{confounding}_{_safe_name(args.sample_name)}_{tag_extra}",
        run_dir,
    )
    service = _input_service(args, logger)

    adata_st = service.read_st_adata(conf.st_file_path)
    adata_real = service.read_real_adata(conf.gt_svc_file_path)
    adata_sc = service.read_sc_ref_adata(conf.sc_ref_file_path)
    ensure_all_cells_in_spot(adata_st, logger=logger, real_adata=adata_real)
    adata_st, adata_real = _subset_sr_by_spots(adata_st, adata_real, args.sample_size, args.seed)
    adata_st = _collapse_identity(adata_st, conf.cell_type_col, conf.confidence_col)
    adata_sc = _collapse_identity(adata_sc, conf.cell_type_col, conf.confidence_col)

    runner = ScSVCSr(adata_st, adata_sc, _NoPmOnCellConfig(conf), adata_real, logger)
    if getattr(runner.spot_sr, "pm_on_cell", None) is not None:
        raise AssertionError("identity-free SR ablation must not load PM_on_cell")
    _run_identity_free_sr(
        runner,
        normalize_spots=bool(args.sr_normalize_spots),
        normalize_output=bool(args.sr_normalize_output),
    )
    meta = _ablation_meta(
        route=confounding,
        family="batch_effect_spot_size",
        extra={
            "spot_size": int(spot_size),
            "gt_svc_file": conf.gt_svc_file,
            "sc_ref_file": conf.sc_ref_file,
            "pm_on_cell": "not used",
            "spot_cell_type_distribution": "not used",
            "spot_to_cell_initialization": "uniform mass-conserving distribution",
            "local_refinement": "identity-free graph OT over pooled virtual cells",
        },
    )
    primary = "sc_svc_dec_graphagg" if "sc_svc_dec_graphagg" in runner.svc else "sc_svc_dec"
    return _finish_case(
        outputs=dict(runner.svc),
        real_adata=adata_real,
        run_dir=run_dir,
        logger=logger,
        primary_key=primary,
        meta=meta,
        save_outputs=not args.no_save_outputs,
    )


@contextmanager
def _maybe_disable_impute_cache(allow_cache: bool):
    original = os.environ.get("REVISE_GENE_COMPARE_CACHE")
    if not allow_cache and "REVISE_GENE_COMPARE_CACHE" in os.environ:
        del os.environ["REVISE_GENE_COMPARE_CACHE"]
    try:
        yield
    finally:
        if original is not None:
            os.environ["REVISE_GENE_COMPARE_CACHE"] = original


def _run_impute_case(args: argparse.Namespace, confounding: str) -> Dict[str, object]:
    conf = _impute_conf(args, confounding)
    _disable_posterior_conditioning(conf)
    run_dir = Path(conf.result_dir)
    logger = build_run_logger(f"identity_free_{confounding}_{_safe_name(args.sample_name)}", run_dir)
    service = _input_service(args, logger)

    adata_st = service.read_st_adata(conf.st_file_path)
    adata_real = service.read_real_adata(conf.gt_svc_file_path)
    adata_sc = service.read_sc_ref_adata(conf.sc_ref_file_path)
    adata_st, adata_real = _subset_pair_by_obs(adata_st, adata_real, args.sample_size, args.seed)
    adata_st = _collapse_identity(adata_st, conf.cell_type_col, conf.confidence_col)
    adata_sc = _collapse_identity(adata_sc, conf.cell_type_col, conf.confidence_col)

    runner = ScSVCImpute(adata_st, adata_sc, conf, adata_real, logger)
    with _maybe_disable_impute_cache(bool(args.allow_impute_cache)):
        all_panel_sc, sc_subcluster = _build_identity_free_all_panel_subclusters(
            runner.sc_ref_adata,
            conf,
            logger=logger,
        )
        n_subclusters = int(all_panel_sc.obs[sc_subcluster].nunique())
        conf.rec_impute_n_neighbors = max(1, n_subclusters)
        conf.rec_impute_method = "weighted"
        conf.rec_impute_prune_flag = False
        runner.svc["sc_svc_impute_identity_free"] = runner.local_impute(all_panel_sc, sc_subcluster)
    meta = _ablation_meta(
        route=confounding,
        family="gene_panel_gene_dropout",
        extra={
            "implementation": "identity-free all-panel local imputation",
            "reference_cell_type_column": "collapsed before all-panel graph/Leiden subclustering",
            "subcluster_method": "main_all_panel_graph_leiden",
            "graph_backend": "revise.backend.ops.topology.get_adjacency_graph",
            "graph_data_type": "sc",
            "graph_neighbors_method": "pca",
            "graph_alpha": 0,
            "scanpy_sparse_stats_patch": True,
            "scanpy_neighbors_transformer": "sklearn",
            "subcluster_key": sc_subcluster,
            "subcluster_resolution": int(conf.rec_subcluster_resolution),
            "n_subclusters": n_subclusters,
            "graph_gene_neighbors": 30,
            "final_impute_neighbors": int(conf.rec_impute_n_neighbors),
            "final_impute_method": str(conf.rec_impute_method),
            "impute_prune": bool(conf.rec_impute_prune_flag),
            "impute_cache": "allowed" if args.allow_impute_cache else "disabled",
        },
    )
    return _finish_case(
        outputs=dict(runner.svc),
        real_adata=adata_real,
        run_dir=run_dir,
        logger=logger,
        primary_key="sc_svc_impute_identity_free",
        meta=meta,
        save_outputs=not args.no_save_outputs,
    )


@contextmanager
def _main_graph_compatibility_patches():
    """Keep REVISE's main graph path usable on large sparse references."""
    original_sparse_mean_variance_axis = scanpy_preprocess_utils.sparse_mean_variance_axis
    original_neighbors = sc.pp.neighbors

    def safe_sparse_mean_variance_axis(mtx, axis: int):
        if not sparse.issparse(mtx):
            raise TypeError("expected a scipy sparse matrix")
        if axis == 0:
            mean = np.asarray(mtx.mean(axis=0), dtype=np.float64).ravel()
            mean_sq = np.asarray(mtx.multiply(mtx).mean(axis=0), dtype=np.float64).ravel()
        elif axis == 1:
            mean = np.asarray(mtx.mean(axis=1), dtype=np.float64).ravel()
            mean_sq = np.asarray(mtx.multiply(mtx).mean(axis=1), dtype=np.float64).ravel()
        else:
            raise ValueError("axis must be 0 or 1")
        variance = np.maximum(mean_sq - mean**2, 0.0)
        return mean, variance

    def neighbors_with_stable_backend(*args, **kwargs):
        kwargs.setdefault("transformer", "sklearn")
        return original_neighbors(*args, **kwargs)

    scanpy_preprocess_utils.sparse_mean_variance_axis = safe_sparse_mean_variance_axis
    sc.pp.neighbors = neighbors_with_stable_backend
    try:
        yield
    finally:
        scanpy_preprocess_utils.sparse_mean_variance_axis = original_sparse_mean_variance_axis
        sc.pp.neighbors = original_neighbors


def _build_identity_free_all_panel_subclusters(adata_sc, conf, logger=None):
    """Mirror REVISE all-panel subclustering after collapsing identity to one group."""
    adata = adata_sc.copy()
    cell_type_col = conf.cell_type_col
    subcluster_key = f"leiden_{int(conf.rec_subcluster_resolution)}"

    parts = []
    cts = list(adata.obs[cell_type_col].unique())
    for select_ct in tqdm(cts, desc="Identity-free all-panel subclusters"):
        ct_adata_sc = adata[adata.obs[cell_type_col] == select_ct].copy()
        if ct_adata_sc.n_obs == 0:
            continue
        if ct_adata_sc.n_obs < 2:
            ct_adata_sc.obs[subcluster_key] = [f"{select_ct}_0"] * ct_adata_sc.n_obs
            parts.append(ct_adata_sc)
            continue

        with _main_graph_compatibility_patches():
            adjacency_graph_sc = get_adjacency_graph(
                ct_adata_sc,
                data_type="sc",
                neighbors_method="pca",
                alpha=0,
            )
        sc.tl.leiden(
            ct_adata_sc,
            adjacency=adjacency_graph_sc,
            resolution=int(conf.rec_subcluster_resolution),
            key_added=subcluster_key,
        )
        ct_adata_sc.obs[subcluster_key] = [
            f"{select_ct}_{label}" for label in ct_adata_sc.obs[subcluster_key].astype(str)
        ]
        parts.append(ct_adata_sc)

    if not parts:
        raise ValueError("identity-free all-panel subclustering produced no reference cells")
    out = sc.concat(parts)
    if logger is not None:
        logger.info(
            "[identity-free] all-panel subclusters: key=%s groups=%s cells=%s",
            subcluster_key,
            int(out.obs[subcluster_key].nunique()),
            int(out.n_obs),
        )
    return out, subcluster_key


def _append_result(results: List[Dict[str, object]], tag: str, result: Dict[str, object]) -> None:
    item = {"tag": tag}
    item.update(result)
    results.append(item)
    status = "OK" if result.get("ok") else "FAIL"
    print(f"[{status}] {tag} -> {result.get('run_dir') or result.get('error')}")


def _safe_run(fn, *args, **kwargs) -> Dict[str, object]:
    try:
        return fn(*args, **kwargs)
    except Exception as exc:  # pragma: no cover - CLI aggregation path
        return {
            "ok": False,
            "run_dir": None,
            "error": f"{type(exc).__name__}: {exc}",
            "traceback": traceback.format_exc(),
        }


def _selected_groups(args: argparse.Namespace) -> set[str]:
    if args.benchmark_group == "all":
        return {"segmentation_bin2cell", "batch_effect_spot_size", "gene_panel_gene_dropout"}
    return {args.benchmark_group}


def _selected_confoundings(args: argparse.Namespace) -> set[str] | None:
    if args.confoundings is None:
        return None
    selected = set(_parse_str_list(args.confoundings))
    valid = {"segmentation", "bin2cell", "batch_effect", "spot_size", "gene_panel", "gene_dropout"}
    unknown = sorted(selected - valid)
    if unknown:
        raise ValueError(f"Unknown --confoundings entries: {unknown}")
    return selected


def _wants_confounding(selected: set[str] | None, confounding: str) -> bool:
    return selected is None or confounding in selected


def main(args: argparse.Namespace) -> None:
    set_global_seed(args.seed, deterministic=True)
    results: List[Dict[str, object]] = []
    groups = _selected_groups(args)
    selected_confoundings = _selected_confoundings(args)

    if "segmentation_bin2cell" in groups:
        if _wants_confounding(selected_confoundings, "segmentation"):
            for seg_method in _parse_str_list(args.seg_methods):
                result = _safe_run(_run_segmentation_like, args, "segmentation", seg_method)
                _append_result(results, f"segmentation:{seg_method}", result)
        if _wants_confounding(selected_confoundings, "bin2cell"):
            for seg_method in BIN2CELL_METHODS:
                result = _safe_run(_run_segmentation_like, args, "bin2cell", seg_method)
                _append_result(results, f"bin2cell:{seg_method}", result)

    if "batch_effect_spot_size" in groups:
        st_file = args.st_file or "xenium_spot.h5ad"
        spot_sizes = _discover_spot_sizes(args, st_file)
        if _wants_confounding(selected_confoundings, "batch_effect"):
            for spot_size in spot_sizes:
                for batch_num in _parse_int_list(args.batch_nums):
                    gt_svc_file, sc_ref_file = _batch_spec(batch_num)
                    result = _safe_run(
                        _run_sr_case,
                        args,
                        confounding="batch_effect",
                        spot_size=spot_size,
                        gt_svc_file=gt_svc_file,
                        sc_ref_file=sc_ref_file,
                        tag_extra=f"{spot_size}_{batch_num}",
                    )
                    _append_result(results, f"batch_effect:{spot_size}_{batch_num}", result)

        if _wants_confounding(selected_confoundings, "spot_size"):
            for spot_size in _parse_int_list(args.spot_sizes):
                result = _safe_run(
                    _run_sr_case,
                    args,
                    confounding="spot_size",
                    spot_size=spot_size,
                    gt_svc_file=args.gt_svc_file or "selected_xenium.h5ad",
                    sc_ref_file=args.sc_ref_file or "real_sc_ref_all.h5ad",
                    tag_extra=str(spot_size),
                )
                _append_result(results, f"spot_size:{spot_size}", result)

    if "gene_panel_gene_dropout" in groups:
        for confounding in ("gene_panel", "gene_dropout"):
            if _wants_confounding(selected_confoundings, confounding):
                result = _safe_run(_run_impute_case, args, confounding)
                _append_result(results, confounding, result)

    report = {
        "ablation": "identity_free_local_refinement",
        "benchmark_group": args.benchmark_group,
        "sample_name": args.sample_name,
        "dataset_task": args.dataset_task,
        "seed": args.seed,
        "ok": all(item.get("ok") for item in results),
        "total_runs": len(results),
        "passed_runs": sum(1 for item in results if item.get("ok")),
        "results": results,
    }
    print(json.dumps(report, ensure_ascii=False, indent=2, allow_nan=False))
    if not report["ok"]:
        raise SystemExit(1)


if __name__ == "__main__":
    cli_args = get_args()
    print(cli_args)
    main(cli_args)
