from __future__ import annotations

import argparse
import json
import os
import sys
import tempfile
from dataclasses import asdict
from dataclasses import dataclass
from pathlib import Path
from typing import Dict
from typing import Iterable
from typing import List
from typing import Tuple

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

# Keep scientific stack caches in writable temp paths so this script can run
# in restricted environments (CI/sandbox/notebook terminals).
os.environ.setdefault("NUMBA_CACHE_DIR", os.path.join(tempfile.gettempdir(), "numba_cache"))
os.environ.setdefault("NUMBA_DISABLE_JIT", "1")
os.environ.setdefault("MPLCONFIGDIR", os.path.join(tempfile.gettempdir(), "mpl_cache"))

import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse

from revise.analysis.metrics import compute_metric
from revise.backend.runners.sp_svc_application import SpSVC as LegacySpApplication
from revise.backend.runners.sp_svc_benchmark import SpSVC as LegacySpBenchmark
from revise.config.runner_conf import ApplicationSpConf
from revise.config.runner_conf import BenchmarkSegConf
from revise.framework import REVISEPipeline
from revise.utils.logging import Logger


@dataclass
class CaseReport:
    case: str
    ok: bool
    summary: Dict[str, object]


class _NoOpLogger:
    """Minimal logger for metric helpers that require logger.info()."""

    def info(self, *_args, **_kwargs) -> None:
        return None


def _to_dense(x) -> np.ndarray:
    if sparse.issparse(x):
        return x.toarray()
    return np.asarray(x)


def _prepare_compare(
    legacy_adata,
    unified_adata,
) -> Tuple[dict, object, object]:
    """Build direct-order checks and aligned views used for matrix diffs."""
    shape_equal = legacy_adata.shape == unified_adata.shape
    obs_order_equal = np.array_equal(legacy_adata.obs_names.to_numpy(), unified_adata.obs_names.to_numpy())
    var_order_equal = np.array_equal(legacy_adata.var_names.to_numpy(), unified_adata.var_names.to_numpy())

    if shape_equal and obs_order_equal and var_order_equal:
        return {
            "shape_equal": True,
            "obs_order_equal": True,
            "var_order_equal": True,
            "shared_obs": int(legacy_adata.n_obs),
            "shared_var": int(legacy_adata.n_vars),
            "aligned_by_sorting": False,
        }, legacy_adata, unified_adata

    # When direct order differs, compare on shared obs/var sorted index to
    # isolate algorithm differences from ordering-only differences.
    shared_obs = legacy_adata.obs_names.intersection(unified_adata.obs_names).sort_values()
    shared_var = legacy_adata.var_names.intersection(unified_adata.var_names).sort_values()
    l = legacy_adata[shared_obs, shared_var].copy()
    u = unified_adata[shared_obs, shared_var].copy()
    return {
        "shape_equal": shape_equal,
        "obs_order_equal": obs_order_equal,
        "var_order_equal": var_order_equal,
        "shared_obs": int(shared_obs.size),
        "shared_var": int(shared_var.size),
        "aligned_by_sorting": True,
    }, l, u


def _series_equal(lhs: pd.Series, rhs: pd.Series) -> bool:
    if pd.api.types.is_numeric_dtype(lhs) and pd.api.types.is_numeric_dtype(rhs):
        return bool(np.allclose(lhs.to_numpy(), rhs.to_numpy(), rtol=0.0, atol=0.0, equal_nan=True))
    return bool(np.array_equal(lhs.astype(str).to_numpy(), rhs.astype(str).to_numpy()))


def _compare_obs_columns(legacy_adata, unified_adata, columns: Iterable[str]) -> Dict[str, bool | str]:
    report: Dict[str, bool | str] = {}
    for col in columns:
        if col not in legacy_adata.obs or col not in unified_adata.obs:
            report[col] = "missing"
            continue
        report[col] = _series_equal(legacy_adata.obs[col], unified_adata.obs[col])
    return report


def _max_abs_diff(legacy_adata, unified_adata) -> float:
    l = _to_dense(legacy_adata.X).astype(np.float64, copy=False)
    u = _to_dense(unified_adata.X).astype(np.float64, copy=False)
    if l.shape != u.shape:
        return float("inf")
    return float(np.max(np.abs(l - u))) if l.size else 0.0


def _max_abs_delta_allow_special(a: np.ndarray, b: np.ndarray) -> float:
    """Return max abs delta while treating same-position NaN/Inf as equal."""
    a = np.asarray(a, dtype=np.float64)
    b = np.asarray(b, dtype=np.float64)
    if a.shape != b.shape:
        return float("inf")

    # Equivalent undefined values should not be treated as mismatches.
    equal_special = (np.isnan(a) & np.isnan(b)) | (np.isposinf(a) & np.isposinf(b)) | (
        np.isneginf(a) & np.isneginf(b)
    )
    delta = np.zeros_like(a, dtype=np.float64)
    valid_mask = ~equal_special
    delta[valid_mask] = np.abs(a[valid_mask] - b[valid_mask])

    # Any remaining NaN/Inf indicates an actual mismatch in undefined behavior.
    delta = np.nan_to_num(delta, nan=np.inf, posinf=np.inf, neginf=np.inf)
    return float(np.max(delta)) if delta.size else 0.0


def _legacy_preprocess_sp_application(adata, data_type: str):
    """Mirror legacy `application_sp_SVC_recon.py` preprocessing exactly."""
    adata = adata.copy()
    if data_type == "st":
        sc.pp.filter_cells(adata, min_counts=20)
        sc.pp.filter_genes(adata, min_cells=30)
        return adata

    if data_type != "sc":
        raise ValueError(f"Unsupported data_type: {data_type}")

    sc.pp.filter_cells(adata, min_genes=20)
    sc.pp.filter_genes(adata, min_cells=50)
    for col in ("Level1", "Level2"):
        if col in adata.obs:
            values = adata.obs[col].astype(str)
            replace_map = {v: v.replace("/", "_") for v in values.unique() if "/" in v}
            if replace_map:
                adata.obs[col] = adata.obs[col].replace(replace_map)
    return adata


def run_application_hst_bin2cell(
    *,
    data_root: Path,
    output_root: Path,
    sample_name: str,
    sample_size: int,
) -> CaseReport:
    # ----------------------------
    # 1) Legacy baseline execution
    # ----------------------------
    legacy_root = output_root / "legacy" / "application_hst_bin2cell"
    unified_root = output_root / "unified" / "application_hst_bin2cell"
    legacy_root.mkdir(parents=True, exist_ok=True)
    unified_root.mkdir(parents=True, exist_ok=True)

    conf = ApplicationSpConf(
        sample_name=sample_name,
        raw_data_path=str(data_root),
        result_root_path=str(legacy_root),
        cell_type_col="Level1",
        confidence_col="Confidence",
        unknown_key="Unknown",
        st_file="Xenium.h5ad",
        sc_ref_file="adata_sc_all_reanno.h5ad",
        annotate_mode="pot",
        plot_flag=False,
    )
    os.makedirs(conf.result_dir, exist_ok=True)
    legacy_logger = Logger(
        name="parity_legacy_application_sp",
        log_file=str(Path(conf.result_dir) / "parity_legacy_application_sp.log"),
    ).get_logger()

    adata_st = sc.read_h5ad(conf.st_file_path)
    sc.pp.subsample(adata_st, n_obs=int(sample_size), random_state=0)
    adata_st = _legacy_preprocess_sp_application(adata_st, "st")

    adata_sc = sc.read_h5ad(conf.sc_ref_file_path)
    adata_sc = adata_sc[adata_sc.obs["Patient"] == sample_name, :].copy()
    adata_sc = _legacy_preprocess_sp_application(adata_sc, "sc")

    legacy_runner = LegacySpApplication(adata_st, adata_sc, conf, legacy_logger)
    legacy_runner.global_anchoring()
    legacy_runner.local_refinement()
    legacy_out = legacy_runner.svc["sp_svc"].copy()

    # ----------------------------
    # 2) Unified framework execution
    # ----------------------------
    pipeline = REVISEPipeline(config_path="revise/revise.yaml")
    unified_svc = pipeline.run(
        profile="application_sp",
        runtime_overrides={"platform": "hST", "confounding": "bin2cell", "compatibility_mode": True},
        io_overrides={
            "data_root": str(data_root),
            "sample_name": sample_name,
            "st_file": "Xenium.h5ad",
            "sc_ref_file": "adata_sc_all_reanno.h5ad",
            "patient_key": "Patient",
            "sample_size": int(sample_size),
            "output_root": str(unified_root),
        },
        set_overrides=[],
        dry_run=False,
    )
    unified_out = unified_svc.spatial
    if unified_out is None:
        raise RuntimeError("Unified application output is empty (svc.spatial is None)")

    # ----------------------------
    # 3) Parity comparison
    # ----------------------------
    order_report, legacy_cmp, unified_cmp = _prepare_compare(legacy_out, unified_out)
    max_diff = _max_abs_diff(legacy_cmp, unified_cmp)
    obs_cols_report = _compare_obs_columns(
        legacy_cmp,
        unified_cmp,
        columns=("Level1", "Confidence", "max_score"),
    )
    cols_ok = all(v is True for v in obs_cols_report.values() if v != "missing")

    ok = bool(max_diff == 0.0 and cols_ok and order_report["shared_obs"] > 0 and order_report["shared_var"] > 0)
    summary = {
        **order_report,
        "legacy_shape": list(legacy_out.shape),
        "unified_shape": list(unified_out.shape),
        "max_abs_diff": max_diff,
        "obs_columns_equal": obs_cols_report,
        "legacy_run_dir": conf.result_dir,
        "unified_run_dir": unified_svc.provenance.get("run_dir"),
    }
    return CaseReport(case="application_hST_bin2cell", ok=ok, summary=summary)


def _subsample_pair_by_obs(adata_a, adata_b, n_obs: int, seed: int) -> Tuple[object, object]:
    """Deterministically subsample adata_a and keep adata_b aligned by obs."""
    if n_obs <= 0 or n_obs >= adata_a.n_obs:
        keep = adata_a.obs_names
    else:
        rng = np.random.RandomState(seed)
        keep = pd.Index(rng.choice(adata_a.obs_names.to_numpy(), size=n_obs, replace=False))
    shared = keep.intersection(adata_b.obs_names)
    return adata_a[shared, :].copy(), adata_b[shared, :].copy()


def run_benchmark_sim2real_bin2cell(
    *,
    data_root: Path,
    output_root: Path,
    sample_name: str,
    sample_size: int,
) -> CaseReport:
    # ----------------------------
    # 1) Legacy baseline execution
    # ----------------------------
    legacy_root = output_root / "legacy" / "benchmark_sim2real_bin2cell"
    unified_root = output_root / "unified" / "benchmark_sim2real_bin2cell"
    legacy_root.mkdir(parents=True, exist_ok=True)
    unified_root.mkdir(parents=True, exist_ok=True)

    conf = BenchmarkSegConf(
        sample_name=sample_name,
        raw_data_path=str(data_root),
        result_root_path=str(legacy_root),
        cell_type_col="Level1",
        confidence_col="Confidence",
        unknown_key="Unknown",
        st_file="xenium_spot.h5ad",
        gt_svc_file="selected_xenium.h5ad",
        sc_ref_file="real_sc_ref.h5ad",
        seg_method="bin2cell",
        annotate_mode="pot",
    )
    os.makedirs(conf.result_dir, exist_ok=True)
    legacy_logger = Logger(
        name="parity_legacy_benchmark_sp",
        log_file=str(Path(conf.result_dir) / "parity_legacy_benchmark_sp.log"),
    ).get_logger()

    adata_st = sc.read_h5ad(conf.st_file_path)
    adata_gt = sc.read_h5ad(conf.gt_svc_file_path)
    adata_sc = sc.read_h5ad(conf.sc_ref_file_path)
    adata_st, adata_gt = _subsample_pair_by_obs(adata_st, adata_gt, n_obs=int(sample_size), seed=0)

    legacy_runner = LegacySpBenchmark(adata_st, adata_sc, conf, adata_gt, legacy_logger)
    legacy_runner.global_anchoring()
    legacy_runner.local_refinement()
    legacy_out = legacy_runner.svc["sp_svc"].copy()

    # ----------------------------
    # 2) Unified framework execution
    # ----------------------------
    pipeline = REVISEPipeline(config_path="revise/revise.yaml")
    unified_svc = pipeline.run(
        profile="benchmark_bin2cell",
        runtime_overrides={"platform": "sim2real", "confounding": "bin2cell", "compatibility_mode": True},
        io_overrides={
            "data_root": str(data_root),
            "sample_name": sample_name,
            "st_file": "xenium_spot.h5ad",
            "gt_svc_file": "selected_xenium.h5ad",
            "sc_ref_file": "real_sc_ref.h5ad",
            "seg_method": "bin2cell",
            "sample_size": int(sample_size),
            "output_root": str(unified_root),
        },
        set_overrides=[],
        dry_run=False,
    )
    unified_out = unified_svc.spatial
    if unified_out is None:
        raise RuntimeError("Unified benchmark output is empty (svc.spatial is None)")

    # ----------------------------
    # 3) Parity comparison
    # ----------------------------
    order_report, legacy_cmp, unified_cmp = _prepare_compare(legacy_out, unified_out)
    max_diff = _max_abs_diff(legacy_cmp, unified_cmp)

    # Metric parity is evaluated on identically ordered slices.
    gt_cmp = adata_gt[legacy_cmp.obs_names, legacy_cmp.var_names].copy()
    metric_logger = _NoOpLogger()
    metric_cols = ["PCC", "SSIM", "MSE", "NRMSE"]
    metric_legacy = compute_metric(gt_cmp, legacy_cmp, metric_logger, adata_process=False, normalize=True)
    metric_unified = compute_metric(gt_cmp, unified_cmp, metric_logger, adata_process=False, normalize=True)
    metric_delta = {
        col: _max_abs_delta_allow_special(metric_legacy[col].to_numpy(), metric_unified[col].to_numpy())
        for col in metric_cols
    }
    metric_ok = all(v == 0.0 for v in metric_delta.values())

    ok = bool(max_diff == 0.0 and metric_ok and order_report["shared_obs"] > 0 and order_report["shared_var"] > 0)
    summary = {
        **order_report,
        "legacy_shape": list(legacy_out.shape),
        "unified_shape": list(unified_out.shape),
        "max_abs_diff": max_diff,
        "metric_delta_max_abs": metric_delta,
        "legacy_run_dir": conf.result_dir,
        "unified_run_dir": unified_svc.provenance.get("run_dir"),
    }
    return CaseReport(case="benchmark_sim2real_bin2cell", ok=ok, summary=summary)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser("Validate legacy vs unified parity on raw_data")
    parser.add_argument("--real-data-root", default="raw_data/Real_application", help="Root for application data")
    parser.add_argument(
        "--sim2real-data-root",
        default="raw_data/Sim2Real-ST/bin2cell",
        help="Root for sim2real bin2cell benchmark data",
    )
    parser.add_argument("--sample-name-application", default="P2CRC", help="Sample for application parity case")
    parser.add_argument(
        "--sample-name-benchmark",
        default="P2CRC/cut_part1",
        help="Sample for benchmark parity case (supports nested sample ids)",
    )
    parser.add_argument("--sample-size-application", type=int, default=50, help="Subsample size for application case")
    parser.add_argument("--sample-size-benchmark", type=int, default=300, help="Subsample size for benchmark case")
    parser.add_argument("--output-dir", default="results_unified/parity_raw_data", help="Output directory for logs/reports")
    parser.add_argument(
        "--report-file",
        default=None,
        help="Optional explicit report path; defaults to <output-dir>/parity_report.json",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()

    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    report_path = Path(args.report_file) if args.report_file else output_dir / "parity_report.json"

    app_case = run_application_hst_bin2cell(
        data_root=Path(args.real_data_root),
        output_root=output_dir,
        sample_name=args.sample_name_application,
        sample_size=int(args.sample_size_application),
    )
    bench_case = run_benchmark_sim2real_bin2cell(
        data_root=Path(args.sim2real_data_root),
        output_root=output_dir,
        sample_name=args.sample_name_benchmark,
        sample_size=int(args.sample_size_benchmark),
    )

    all_cases: List[CaseReport] = [app_case, bench_case]
    report = {
        "ok": all(item.ok for item in all_cases),
        "cases": [asdict(item) for item in all_cases],
    }
    report_path.write_text(json.dumps(report, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")

    print(json.dumps(report, ensure_ascii=False, indent=2))
    if not report["ok"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
