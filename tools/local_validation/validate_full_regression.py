from __future__ import annotations

import argparse
import json
import os
import sys
import tempfile
import time
import types
from dataclasses import asdict
from dataclasses import dataclass
from pathlib import Path
from typing import Any
from typing import Dict
from typing import Iterable
from typing import List
from typing import Optional
from typing import Tuple

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

# Keep scientific stack caches writable in restricted terminals.
os.environ.setdefault("NUMBA_CACHE_DIR", os.path.join(tempfile.gettempdir(), "numba_cache"))
os.environ.setdefault("NUMBA_DISABLE_JIT", "1")
os.environ.setdefault("MPLCONFIGDIR", os.path.join(tempfile.gettempdir(), "mpl_cache"))

import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse

# Lightweight stub so benchmark-only runs do not hard-fail on optional gseapy.
if "gseapy" not in sys.modules:
    gp = types.ModuleType("gseapy")

    class _EnrichrRes:
        def __init__(self):
            self.results = pd.DataFrame()

    def _enrichr(*_args, **_kwargs):
        return _EnrichrRes()

    def _enrichment_map(*_args, **_kwargs):
        return pd.DataFrame(), pd.DataFrame()

    gp.enrichr = _enrichr
    gp.enrichment_map = _enrichment_map
    sys.modules["gseapy"] = gp

from revise.framework import REVISEPipeline
from revise.utils import set_global_seed

try:
    import revise_legacy.application as legacy_application
    import revise_legacy.benchmark as legacy_benchmark
    from revise_legacy.conf.application_sc_conf import ApplicationScConf
    from revise_legacy.conf.application_sp_conf import ApplicationSpConf
    from revise_legacy.conf.benchmark_impute_conf import BenchmarkImputeConf
    from revise_legacy.conf.benchmark_seg_conf import BenchmarkSegConf
    from revise_legacy.conf.benchmark_sr_conf import BenchmarkSrConf
    from revise_legacy.tools.log import Logger as LegacyLogger
    _REVISE_LEGACY_IMPORT_ERROR = None
except ModuleNotFoundError as exc:
    legacy_application = None
    legacy_benchmark = None
    ApplicationScConf = None
    ApplicationSpConf = None
    BenchmarkImputeConf = None
    BenchmarkSegConf = None
    BenchmarkSrConf = None
    LegacyLogger = None
    _REVISE_LEGACY_IMPORT_ERROR = exc


def _require_revise_legacy() -> None:
    if _REVISE_LEGACY_IMPORT_ERROR is None:
        return
    raise ModuleNotFoundError(
        "validate_full_regression.py requires the external revise_legacy package. "
        "Install or expose revise_legacy on PYTHONPATH before running this local maintenance validator."
    ) from _REVISE_LEGACY_IMPORT_ERROR


SEG_METHODS = ["seg_1", "seg_2", "seg_3", "seg_4"]
SPOT_SIZES = [20, 50, 100, 200]
BATCH_SPECS = [
    ("batch_effect:50_1", "selected_xenium.h5ad", "selected_xenium.h5ad"),
    ("batch_effect:50_2", "selected_xenium.h5ad", "real_sc_ref_part.h5ad"),
    ("batch_effect:50_3", "selected_xenium.h5ad", "real_sc_ref_all.h5ad"),
    ("batch_effect:50_4", "selected_xenium.h5ad", "real_sc_ref_others.h5ad"),
]
GENE_COMPARE_CACHE_ENV = "REVISE_GENE_COMPARE_CACHE"


@dataclass
class BenchmarkCase:
    tag: str
    cf: str
    profile: str
    data_root: str
    sample_name: str
    st_file: str
    gt_svc_file: str
    sc_ref_file: str
    seg_method: Optional[str] = None
    spot_size: Optional[int] = None


@dataclass
class CaseResult:
    case: str
    ok: bool
    elapsed_sec: float
    summary: Dict[str, Any]


def _to_dense(x) -> np.ndarray:
    if sparse.issparse(x):
        return x.toarray()
    return np.asarray(x)


def _max_abs_delta_allow_special(a: np.ndarray, b: np.ndarray) -> float:
    a = np.asarray(a, dtype=np.float64)
    b = np.asarray(b, dtype=np.float64)
    if a.shape != b.shape:
        return float("inf")
    equal_special = (np.isnan(a) & np.isnan(b)) | (np.isposinf(a) & np.isposinf(b)) | (
        np.isneginf(a) & np.isneginf(b)
    )
    delta = np.zeros_like(a, dtype=np.float64)
    valid = ~equal_special
    delta[valid] = np.abs(a[valid] - b[valid])
    delta = np.nan_to_num(delta, nan=np.inf, posinf=np.inf, neginf=np.inf)
    return float(np.max(delta)) if delta.size else 0.0


def _prepare_compare(legacy_adata, unified_adata) -> Tuple[Dict[str, Any], Any, Any]:
    shape_equal = legacy_adata.shape == unified_adata.shape
    obs_order_equal = np.array_equal(legacy_adata.obs_names.to_numpy(), unified_adata.obs_names.to_numpy())
    var_order_equal = np.array_equal(legacy_adata.var_names.to_numpy(), unified_adata.var_names.to_numpy())
    if shape_equal and obs_order_equal and var_order_equal:
        return (
            {
                "shape_equal": True,
                "obs_order_equal": True,
                "var_order_equal": True,
                "shared_obs": int(legacy_adata.n_obs),
                "shared_var": int(legacy_adata.n_vars),
                "aligned_by_sorting": False,
            },
            legacy_adata,
            unified_adata,
        )

    shared_obs = legacy_adata.obs_names.intersection(unified_adata.obs_names).sort_values()
    shared_var = legacy_adata.var_names.intersection(unified_adata.var_names).sort_values()
    l = legacy_adata[shared_obs, shared_var].copy()
    u = unified_adata[shared_obs, shared_var].copy()
    return (
        {
            "shape_equal": shape_equal,
            "obs_order_equal": obs_order_equal,
            "var_order_equal": var_order_equal,
            "shared_obs": int(shared_obs.size),
            "shared_var": int(shared_var.size),
            "aligned_by_sorting": True,
        },
        l,
        u,
    )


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


def _load_csv(path: Path) -> pd.DataFrame:
    return pd.read_csv(path, index_col=0)


def _compare_csv(old_path: Path, new_path: Path) -> Tuple[bool, Dict[str, Any]]:
    if not old_path.exists():
        return False, {"error": f"missing old file: {old_path}"}
    if not new_path.exists():
        return False, {"error": f"missing new file: {new_path}"}

    old_df = _load_csv(old_path)
    new_df = _load_csv(new_path)
    shape_equal = old_df.shape == new_df.shape
    idx_equal = old_df.index.equals(new_df.index)
    col_equal = old_df.columns.equals(new_df.columns)

    aligned = False
    if not (idx_equal and col_equal):
        if set(old_df.index) != set(new_df.index) or set(old_df.columns) != set(new_df.columns):
            return False, {
                "shape_equal": shape_equal,
                "index_equal": idx_equal,
                "columns_equal": col_equal,
                "error": "row/column sets differ",
            }
        new_df = new_df.loc[old_df.index, old_df.columns]
        aligned = True

    col_delta: Dict[str, float] = {}
    col_exact: Dict[str, bool] = {}
    for col in old_df.columns:
        lhs = old_df[col]
        rhs = new_df[col]
        if pd.api.types.is_numeric_dtype(lhs) and pd.api.types.is_numeric_dtype(rhs):
            delta = _max_abs_delta_allow_special(lhs.to_numpy(), rhs.to_numpy())
            col_delta[col] = delta
            col_exact[col] = bool(delta == 0.0)
        else:
            col_delta[col] = 0.0 if np.array_equal(lhs.astype(str).to_numpy(), rhs.astype(str).to_numpy()) else float("inf")
            col_exact[col] = bool(col_delta[col] == 0.0)

    ok = shape_equal and all(col_exact.values())
    return ok, {
        "shape_equal": shape_equal,
        "index_equal": idx_equal,
        "columns_equal": col_equal,
        "aligned_by_labels": aligned,
        "column_max_abs_delta": col_delta,
        "column_exact_equal": col_exact,
        "ok": ok,
    }


def _legacy_preprocess_sp_application(adata, data_type: str):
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


def _legacy_prepare_sc_application(
    *,
    data_root: Path,
    sample_name: str,
    data_type: str,
    sc_ref_file: str,
    st_min_transcripts: int,
    st_min_cells: int,
    sc_min_cells: int,
):
    adata_sp = sc.read_h5ad(str(data_root / f"{sample_name}_{data_type}.h5ad"))
    if "transcript_counts" not in adata_sp.obs:
        adata_sp.obs["transcript_counts"] = np.asarray(adata_sp.X.sum(axis=1)).ravel()
    adata_sp = adata_sp[adata_sp.obs["transcript_counts"] >= st_min_transcripts, :].copy()
    sc.pp.filter_genes(adata_sp, min_cells=st_min_cells)

    adata_sc = sc.read_h5ad(str(data_root / sc_ref_file))
    adata_sc = adata_sc[adata_sc.obs["Patient"] == sample_name, :]
    adata_sc.obs = adata_sc.obs.loc[:, ["Level1", "Level2"]].copy()
    sc.pp.filter_genes(adata_sc, min_cells=sc_min_cells)
    adata_sc.obs["Level1"] = adata_sc.obs["Level1"].replace({"Mono/Macro": "Mono_Macro"})

    overlap_genes = adata_sp.var_names.intersection(adata_sc.var_names)
    adata_sp = adata_sp[:, overlap_genes]
    return adata_sp, adata_sc


def _build_benchmark_cases(sample_name: str) -> List[BenchmarkCase]:
    cases: List[BenchmarkCase] = []
    for seg in SEG_METHODS:
        cases.append(
            BenchmarkCase(
                tag=f"segmentation:{seg}",
                cf="segmentation",
                profile="benchmark_seg",
                data_root="raw_data/Sim2Real-ST/segmentation",
                sample_name=sample_name,
                st_file="xenium_spot.h5ad",
                gt_svc_file="selected_xenium.h5ad",
                sc_ref_file="real_sc_ref.h5ad",
                seg_method=seg,
            )
        )
    cases.append(
        BenchmarkCase(
            tag="bin2cell:bin2cell",
            cf="bin2cell",
            profile="benchmark_bin2cell",
            data_root="raw_data/Sim2Real-ST/bin2cell",
            sample_name=sample_name,
            st_file="xenium_spot.h5ad",
            gt_svc_file="selected_xenium.h5ad",
            sc_ref_file="real_sc_ref.h5ad",
            seg_method="bin2cell",
        )
    )
    for tag, gt_file, sc_ref in BATCH_SPECS:
        cases.append(
            BenchmarkCase(
                tag=tag,
                cf="batch_effect",
                profile="benchmark_sr_batch",
                data_root="raw_data/Sim2Real-ST/batch_effect",
                sample_name=sample_name,
                st_file="xenium_spot.h5ad",
                gt_svc_file=gt_file,
                sc_ref_file=sc_ref,
                spot_size=50,
            )
        )
    for spot in SPOT_SIZES:
        cases.append(
            BenchmarkCase(
                tag=f"spot_size:{spot}_3",
                cf="spot_size",
                profile="benchmark_sr_spot_size",
                data_root="raw_data/Sim2Real-ST/spot_size",
                sample_name=sample_name,
                st_file="xenium_spot.h5ad",
                gt_svc_file="selected_xenium.h5ad",
                sc_ref_file="real_sc_ref_all.h5ad",
                spot_size=spot,
            )
        )
    cases.append(
        BenchmarkCase(
            tag="gene_panel",
            cf="gene_panel",
            profile="benchmark_impute_panel",
            data_root="raw_data/Sim2Real-ST/gene_panel",
            sample_name=sample_name,
            st_file="selected_xenium.h5ad",
            gt_svc_file="selected_xenium.h5ad",
            sc_ref_file="real_sc_ref.h5ad",
        )
    )
    cases.append(
        BenchmarkCase(
            tag="gene_dropout",
            cf="gene_dropout",
            profile="benchmark_impute_dropout",
            data_root="raw_data/Sim2Real-ST/gene_dropout",
            sample_name=sample_name,
            st_file="selected_xenium.h5ad",
            gt_svc_file="selected_xenium.h5ad",
            sc_ref_file="real_sc_ref.h5ad",
        )
    )
    return cases


def _resolve_gene_compare_cache(
    *,
    explicit_path: Optional[str],
    cf: str,
    sample_name: str,
    auto_discover: bool,
    expected_data_root: Optional[str] = None,
    expected_obs_count: Optional[int] = None,
) -> Optional[Path]:
    def _read_h5ad_n_obs(path: Path) -> Optional[int]:
        if not path.exists():
            return None
        try:
            adata = sc.read_h5ad(str(path), backed="r")
            n_obs = int(adata.n_obs)
            if getattr(adata, "file", None) is not None:
                adata.file.close()
            return n_obs
        except Exception:
            return None

    def _matches_expected(cache_file: Path) -> bool:
        if expected_data_root is None:
            return True
        run_dir = cache_file.parents[2] if len(cache_file.parents) >= 3 else None
        if run_dir is None:
            return False
        merged = run_dir / "merged_config.json"
        if not merged.exists():
            return True
        try:
            cfg = json.loads(merged.read_text(encoding="utf-8"))
        except Exception:
            return False
        io_cfg = cfg.get("io", {})
        if io_cfg.get("sample_name") != sample_name:
            return False
        if io_cfg.get("data_root") != expected_data_root:
            return False

        if expected_obs_count is None:
            return True
        in_panel = cache_file.parent / "adata_sc_in_panel.h5ad"
        all_panel = cache_file.parent / "adata_sc_all_panel.h5ad"
        checked = False
        for candidate in (in_panel, all_panel):
            if not candidate.exists():
                continue
            checked = True
            n_obs = _read_h5ad_n_obs(candidate)
            if n_obs is None or n_obs != expected_obs_count:
                return False
        return True if checked else True

    if explicit_path:
        path = Path(explicit_path)
        if not path.exists():
            raise FileNotFoundError(f"Gene compare cache does not exist: {path}")
        if not _matches_expected(path):
            raise ValueError(
                f"Gene compare cache data_root/sample mismatch for {cf}: {path}. "
                f"expected sample={sample_name}, data_root={expected_data_root}, "
                f"obs_count={expected_obs_count}"
            )
        return path
    if not auto_discover:
        return None

    root = Path("results_unified")
    candidates = [p for p in root.rglob("compare_in_vs_all_panel_moranI.csv") if _matches_expected(p)]
    if not candidates:
        return None
    candidates.sort(key=lambda p: p.stat().st_mtime, reverse=True)
    return candidates[0]


def _infer_expected_obs_count(*, data_root: str, sample_name: str, st_file: str) -> Optional[int]:
    st_path = Path(data_root) / sample_name / st_file
    if not st_path.exists():
        return None
    try:
        adata = sc.read_h5ad(str(st_path), backed="r")
        n_obs = int(adata.n_obs)
        if getattr(adata, "file", None) is not None:
            adata.file.close()
        return n_obs
    except Exception:
        return None


def _expected_legacy_result_dir(case: BenchmarkCase, case_root: Path) -> Path:
    if case.cf in {"segmentation", "bin2cell"}:
        return case_root / case.sample_name / str(case.seg_method)
    if case.cf in {"batch_effect", "spot_size"}:
        return case_root / case.sample_name / f"spot_{int(case.spot_size or 50)}"
    if case.cf in {"gene_panel", "gene_dropout"}:
        return case_root / case.sample_name
    raise ValueError(f"Unsupported benchmark cf: {case.cf}")


def _case_matches_unified_config(case: BenchmarkCase, merged_cfg: Dict[str, Any]) -> bool:
    runtime = merged_cfg.get("runtime", {})
    io_cfg = merged_cfg.get("io", {})
    if runtime.get("platform") != "sim2real":
        return False
    if runtime.get("confounding") != case.cf:
        return False
    if io_cfg.get("sample_name") != case.sample_name:
        return False
    if io_cfg.get("data_root") != case.data_root:
        return False
    if io_cfg.get("st_file") != case.st_file:
        return False
    if io_cfg.get("sc_ref_file") != case.sc_ref_file:
        return False
    if io_cfg.get("gt_svc_file") != case.gt_svc_file:
        return False

    if case.cf in {"segmentation", "bin2cell"}:
        return str(io_cfg.get("seg_method")) == str(case.seg_method)
    if case.cf in {"batch_effect", "spot_size"}:
        return int(io_cfg.get("spot_size", 50)) == int(case.spot_size or 50)
    return True


def _find_existing_unified_run_dir(case: BenchmarkCase, new_root: Path) -> Optional[Path]:
    candidates: List[Tuple[float, Path]] = []
    for cfg_file in new_root.rglob("merged_config.json"):
        run_dir = cfg_file.parent
        metric_file = run_dir / "metrics_normalized.csv"
        if not metric_file.exists():
            continue
        try:
            cfg = json.loads(cfg_file.read_text(encoding="utf-8"))
        except Exception:
            continue
        if not _case_matches_unified_config(case, cfg):
            continue
        candidates.append((cfg_file.stat().st_mtime, run_dir))
    if not candidates:
        return None
    candidates.sort(key=lambda x: x[0], reverse=True)
    return candidates[0][1]


def _run_legacy_benchmark_case(case: BenchmarkCase, case_root: Path) -> Path:
    log_file = case_root / "legacy_case.log"
    logger = LegacyLogger(name=f"legacy_{case.tag}", log_file=str(log_file)).get_logger()

    if case.cf in {"segmentation", "bin2cell"}:
        conf = BenchmarkSegConf(
            sample_name=case.sample_name,
            annotate_mode="pot",
            raw_data_path=case.data_root,
            result_root_path=str(case_root),
            cell_type_col="Level1",
            confidence_col="Confidence",
            unknown_key="Unknown",
            st_file=case.st_file,
            gt_svc_file=case.gt_svc_file,
            sc_ref_file=case.sc_ref_file,
            seg_method=str(case.seg_method),
        )
    elif case.cf in {"batch_effect", "spot_size"}:
        conf = BenchmarkSrConf(
            sample_name=case.sample_name,
            annotate_mode="pot",
            raw_data_path=case.data_root,
            result_root_path=str(case_root),
            cell_type_col="Level1",
            confidence_col="Confidence",
            unknown_key="Unknown",
            st_file=case.st_file,
            gt_svc_file=case.gt_svc_file,
            sc_ref_file=case.sc_ref_file,
            spot_size=int(case.spot_size or 50),
        )
    elif case.cf in {"gene_panel", "gene_dropout"}:
        conf = BenchmarkImputeConf(
            sample_name=case.sample_name,
            annotate_mode="pot",
            raw_data_path=case.data_root,
            result_root_path=str(case_root),
            cell_type_col="Level1",
            confidence_col="Confidence",
            unknown_key="Unknown",
            st_file=case.st_file,
            gt_svc_file=case.gt_svc_file,
            sc_ref_file=case.sc_ref_file,
        )
    else:
        raise ValueError(f"Unsupported benchmark cf: {case.cf}")

    os.makedirs(conf.result_dir, exist_ok=True)
    adata_st = sc.read_h5ad(conf.st_file_path)
    adata_real = sc.read_h5ad(conf.gt_svc_file_path)
    adata_sc = sc.read_h5ad(conf.sc_ref_file_path)

    if case.cf in {"segmentation", "bin2cell"}:
        svc = legacy_benchmark.SpSVC(adata_st, adata_sc, conf, adata_real, logger)
    elif case.cf in {"batch_effect", "spot_size"}:
        svc = legacy_benchmark.ScSVCSr(adata_st, adata_sc, conf, adata_real, logger)
    else:
        svc = legacy_benchmark.ScSVCImpute(adata_st, adata_sc, conf, adata_real, logger)

    legacy_benchmark.main(svc)
    return Path(conf.result_dir)


def _run_unified_benchmark_case(pipeline: REVISEPipeline, case: BenchmarkCase, output_root: Path) -> Path:
    io_overrides: Dict[str, Any] = {
        "data_root": case.data_root,
        "output_root": str(output_root),
        "sample_name": case.sample_name,
        "st_file": case.st_file,
        "gt_svc_file": case.gt_svc_file,
        "sc_ref_file": case.sc_ref_file,
    }
    if case.seg_method is not None:
        io_overrides["seg_method"] = case.seg_method
    if case.spot_size is not None:
        io_overrides["spot_size"] = int(case.spot_size)

    svc = pipeline.run(
        profile=case.profile,
        runtime_overrides={"platform": "sim2real", "confounding": case.cf, "compatibility_mode": True},
        io_overrides=io_overrides,
        set_overrides=["runtime.seed=null"],
        dry_run=False,
    )
    run_dir = svc.provenance.get("run_dir")
    if not run_dir:
        raise RuntimeError(f"Unified benchmark case {case.tag} missing run_dir")
    return Path(run_dir)


def _run_benchmark_regression(
    *,
    config_path: str,
    sample_name: str,
    output_root: Path,
    gene_compare_cache: Dict[str, Optional[Path]],
) -> CaseResult:
    started = time.perf_counter()
    cases = _build_benchmark_cases(sample_name)
    pipeline = REVISEPipeline(config_path=config_path)
    per_case: List[Dict[str, Any]] = []

    for case in cases:
        case_started = time.perf_counter()
        case_slug = case.tag.replace(":", "__")
        old_root = output_root / "legacy_benchmark" / case.cf / case_slug
        new_root = output_root / "unified_benchmark" / case.cf
        old_root.mkdir(parents=True, exist_ok=True)
        new_root.mkdir(parents=True, exist_ok=True)

        old_result_dir = _expected_legacy_result_dir(case, old_root)
        old_metric = old_result_dir / "metrics_normalized.csv"
        old_reused = old_metric.exists()

        new_run_dir = _find_existing_unified_run_dir(case, new_root)
        new_metric = (new_run_dir / "metrics_normalized.csv") if new_run_dir else Path("")
        new_reused = bool(new_run_dir and new_metric.exists())

        cache_path = gene_compare_cache.get(case.cf)
        effective_cache_path = cache_path
        old_cache_env = os.environ.get(GENE_COMPARE_CACHE_ENV)
        if effective_cache_path is not None:
            os.environ[GENE_COMPARE_CACHE_ENV] = str(effective_cache_path)
        else:
            os.environ.pop(GENE_COMPARE_CACHE_ENV, None)

        try:
            if not old_reused:
                set_global_seed(42, deterministic=True)
                old_result_dir = _run_legacy_benchmark_case(case, old_root)
                old_metric = old_result_dir / "metrics_normalized.csv"

            # If no external gene cache was supplied, reuse the freshly available
            # legacy compare/subcluster outputs to keep old/new impute inputs
            # identical within the same regression run.
            if effective_cache_path is None and case.cf in {"gene_panel", "gene_dropout"}:
                legacy_compare = old_result_dir / "compare_in_vs_all_panel_moranI.csv"
                if legacy_compare.exists():
                    effective_cache_path = legacy_compare

            if effective_cache_path is not None:
                os.environ[GENE_COMPARE_CACHE_ENV] = str(effective_cache_path)
            else:
                os.environ.pop(GENE_COMPARE_CACHE_ENV, None)

            if not new_reused:
                set_global_seed(42, deterministic=True)
                new_run_dir = _run_unified_benchmark_case(pipeline, case, new_root)
                new_metric = new_run_dir / "metrics_normalized.csv"
        finally:
            if old_cache_env is None:
                os.environ.pop(GENE_COMPARE_CACHE_ENV, None)
            else:
                os.environ[GENE_COMPARE_CACHE_ENV] = old_cache_env

        metric_ok, metric_report = _compare_csv(old_metric, new_metric)

        extra_compare: Dict[str, Any] = {}
        if case.cf in {"gene_panel", "gene_dropout"}:
            old_moran = old_result_dir / "compare_in_vs_all_panel_moranI.csv"
            new_moran_candidates = sorted(new_run_dir.rglob("compare_in_vs_all_panel_moranI.csv"))
            new_moran = new_moran_candidates[0] if new_moran_candidates else Path("")
            moran_ok, moran_report = _compare_csv(old_moran, new_moran)
            extra_compare["compare_in_vs_all_panel_moranI"] = {
                "ok": moran_ok,
                "report": moran_report,
                "old_path": str(old_moran),
                "new_path": str(new_moran) if new_moran else None,
            }
        case_ok = metric_ok and all(v["ok"] for v in extra_compare.values())

        per_case.append(
            {
                "tag": case.tag,
                "cf": case.cf,
                "ok": case_ok,
                "elapsed_sec": round(time.perf_counter() - case_started, 3),
                "old_metric_path": str(old_metric),
                "new_metric_path": str(new_metric),
                "metric_compare": metric_report,
                "extra_compare": extra_compare,
                "old_result_dir": str(old_result_dir),
                "new_run_dir": str(new_run_dir),
                "gene_compare_cache": str(effective_cache_path) if effective_cache_path else None,
                "reuse": {"legacy_metric_reused": old_reused, "unified_metric_reused": new_reused},
            }
        )

    overall_ok = all(item["ok"] for item in per_case)
    return CaseResult(
        case="benchmark_full",
        ok=overall_ok,
        elapsed_sec=round(time.perf_counter() - started, 3),
        summary={
            "total_cases": len(per_case),
            "passed_cases": sum(1 for item in per_case if item["ok"]),
            "results": per_case,
        },
    )


def _run_application_sp_regression(
    *,
    config_path: str,
    output_root: Path,
    sample_name: str,
    data_root: str,
) -> CaseResult:
    started = time.perf_counter()
    old_root = output_root / "legacy_application_sp"
    new_root = output_root / "unified_application_sp"
    old_root.mkdir(parents=True, exist_ok=True)
    new_root.mkdir(parents=True, exist_ok=True)

    conf = ApplicationSpConf(
        sample_name=sample_name,
        annotate_mode="pot",
        plot_flag=False,
        raw_data_path=data_root,
        result_root_path=str(old_root),
        cell_type_col="Level1",
        confidence_col="Confidence",
        unknown_key="Unknown",
        st_file="Xenium.h5ad",
        sc_ref_file="adata_sc_all_reanno.h5ad",
    )
    os.makedirs(conf.result_dir, exist_ok=True)
    legacy_logger = LegacyLogger(
        name="legacy_application_sp",
        log_file=str(Path(conf.result_dir) / "legacy_application_sp.log"),
    ).get_logger()

    set_global_seed(42, deterministic=True)
    adata_st = sc.read_h5ad(conf.st_file_path)
    adata_st = _legacy_preprocess_sp_application(adata_st, "st")
    adata_sc = sc.read_h5ad(conf.sc_ref_file_path)
    adata_sc = adata_sc[adata_sc.obs["Patient"] == sample_name, :].copy()
    adata_sc = _legacy_preprocess_sp_application(adata_sc, "sc")
    legacy_runner = legacy_application.SpSVC(adata_st, adata_sc, conf, legacy_logger)
    legacy_runner.global_anchoring()
    legacy_runner.local_refinement()
    old_adata = legacy_runner.svc["sp_svc"].copy()
    old_file = Path(conf.result_dir) / "sp_SVC.h5ad"
    old_adata.write_h5ad(old_file)

    pipeline = REVISEPipeline(config_path=config_path)
    set_global_seed(42, deterministic=True)
    svc = pipeline.run(
        profile="application_sp",
        runtime_overrides={"platform": "hST", "confounding": "bin2cell", "compatibility_mode": True},
        io_overrides={
            "data_root": data_root,
            "output_root": str(new_root),
            "sample_name": sample_name,
            "st_file": "Xenium.h5ad",
            "sc_ref_file": "adata_sc_all_reanno.h5ad",
            "patient_key": "Patient",
        },
        set_overrides=["runtime.seed=null"],
        dry_run=False,
    )
    run_dir = Path(svc.provenance["run_dir"])
    new_file = run_dir / "sp_SVC.h5ad"
    new_adata = sc.read_h5ad(new_file)

    order_report, old_cmp, new_cmp = _prepare_compare(old_adata, new_adata)
    max_diff = _max_abs_diff(old_cmp, new_cmp)
    obs_cols_report = _compare_obs_columns(old_cmp, new_cmp, columns=("Level1", "Confidence", "max_score"))
    cols_ok = all(v is True for v in obs_cols_report.values() if v != "missing")
    ok = bool(max_diff == 0.0 and cols_ok and order_report["shared_obs"] > 0 and order_report["shared_var"] > 0)

    return CaseResult(
        case="application_sp",
        ok=ok,
        elapsed_sec=round(time.perf_counter() - started, 3),
        summary={
            **order_report,
            "max_abs_diff": max_diff,
            "obs_columns_equal": obs_cols_report,
            "old_path": str(old_file),
            "new_path": str(new_file),
        },
    )


def _run_application_sc_case(
    *,
    pipeline: REVISEPipeline,
    output_root: Path,
    sample_name: str,
    data_type: str,
    select_ct: str,
    data_root: str,
) -> Dict[str, Any]:
    st_min_transcripts = 60
    st_min_cells = 100
    sc_min_cells = 100
    resolutions = [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0]

    old_out_dir = output_root / "legacy_application_sc" / f"{sample_name}_{data_type}" / select_ct
    old_out_dir.mkdir(parents=True, exist_ok=True)
    conf = ApplicationScConf(
        sample_name=sample_name,
        raw_data_path=data_root,
        result_root_path=str(old_out_dir),
        cell_type_col="Level1",
        confidence_col="Confidence",
        unknown_key="Unknown",
        st_file=f"{data_type}.h5ad",
        sc_ref_file="adata_sc_all_reanno.h5ad",
        annotate_mode="pot",
        annotate_pot_reg=0.1,
        annotate_pot_reg_m=0.0,
        annotate_pot_reg_type="entropy",
        prep_st_min_counts=st_min_transcripts,
        prep_st_min_cells=st_min_cells,
        prep_sc_min_cells=sc_min_cells,
    )
    legacy_logger = LegacyLogger(
        name=f"legacy_application_sc_{select_ct}",
        log_file=str(old_out_dir / "legacy_application_sc.log"),
    ).get_logger()

    set_global_seed(42, deterministic=True)
    adata_sp, adata_sc = _legacy_prepare_sc_application(
        data_root=Path(data_root),
        sample_name=sample_name,
        data_type=data_type,
        sc_ref_file="adata_sc_all_reanno.h5ad",
        st_min_transcripts=st_min_transcripts,
        st_min_cells=st_min_cells,
        sc_min_cells=sc_min_cells,
    )
    legacy_runner = legacy_application.ScSVC(adata_sp, adata_sc, conf, legacy_logger)
    legacy_runner.global_anchoring()
    old_spatial, old_expr = legacy_runner.local_refinement(
        select_ct,
        "Level2",
        resolutions,
        select_res=None,
    )
    old_expr_path = old_out_dir / "sc_SVC_expr.h5ad"
    old_spatial_path = old_out_dir / "sc_SVC_spatial.h5ad"
    old_expr.write_h5ad(old_expr_path)
    old_spatial.write_h5ad(old_spatial_path)

    new_root = output_root / "unified_application_sc"
    new_root.mkdir(parents=True, exist_ok=True)
    set_global_seed(42, deterministic=True)
    svc = pipeline.run(
        profile="application_sc",
        runtime_overrides={"platform": "iST", "confounding": "segmentation", "compatibility_mode": True},
        io_overrides={
            "data_root": data_root,
            "output_root": str(new_root),
            "sample_name": sample_name,
            "st_file": f"{data_type}.h5ad",
            "sc_ref_file": "adata_sc_all_reanno.h5ad",
            "patient_key": "Patient",
        },
        set_overrides=[
            "runtime.seed=null",
            "annotate.mode=pot",
            f"preprocess.st_min_transcripts={st_min_transcripts}",
            f"preprocess.st_min_cells={st_min_cells}",
            f"preprocess.sc_min_cells={sc_min_cells}",
            f"sc.select_ct={select_ct}",
            f"sc.resolutions={json.dumps(resolutions)}",
            "columns.cell_type_col=Level1",
            "columns.sub_cell_type_col=Level2",
        ],
        dry_run=False,
    )
    run_dir = Path(svc.provenance["run_dir"])
    new_expr_path = run_dir / "sc_SVC_expr.h5ad"
    new_spatial_path = run_dir / "sc_SVC_spatial.h5ad"

    new_expr = sc.read_h5ad(new_expr_path)
    new_spatial = sc.read_h5ad(new_spatial_path)

    expr_order, old_expr_cmp, new_expr_cmp = _prepare_compare(old_expr, new_expr)
    spatial_order, old_spatial_cmp, new_spatial_cmp = _prepare_compare(old_spatial, new_spatial)
    expr_diff = _max_abs_diff(old_expr_cmp, new_expr_cmp)
    spatial_diff = _max_abs_diff(old_spatial_cmp, new_spatial_cmp)
    expr_obs = _compare_obs_columns(old_expr_cmp, new_expr_cmp, columns=("SVC_cluster", "Level1", "Level2"))
    spatial_obs = _compare_obs_columns(old_spatial_cmp, new_spatial_cmp, columns=("SVC_cluster", "Level1", "Confidence"))
    expr_ok = expr_diff == 0.0 and all(v is True for v in expr_obs.values() if v != "missing")
    spatial_ok = spatial_diff == 0.0 and all(v is True for v in spatial_obs.values() if v != "missing")
    ok = bool(expr_ok and spatial_ok and expr_order["shared_obs"] > 0 and spatial_order["shared_obs"] > 0)

    return {
        "select_ct": select_ct,
        "ok": ok,
        "old_expr": str(old_expr_path),
        "new_expr": str(new_expr_path),
        "old_spatial": str(old_spatial_path),
        "new_spatial": str(new_spatial_path),
        "expr_compare": {
            **expr_order,
            "max_abs_diff": expr_diff,
            "obs_columns_equal": expr_obs,
            "ok": expr_ok,
        },
        "spatial_compare": {
            **spatial_order,
            "max_abs_diff": spatial_diff,
            "obs_columns_equal": spatial_obs,
            "ok": spatial_ok,
        },
    }


def _run_application_sc_regression(
    *,
    config_path: str,
    output_root: Path,
    sample_name: str,
    data_root: str,
    cell_types: List[str],
) -> CaseResult:
    started = time.perf_counter()
    pipeline = REVISEPipeline(config_path=config_path)
    per_ct: List[Dict[str, Any]] = []
    for ct in cell_types:
        per_ct.append(
            _run_application_sc_case(
                pipeline=pipeline,
                output_root=output_root,
                sample_name=sample_name,
                data_type="Xenium",
                select_ct=ct,
                data_root=data_root,
            )
        )

    ok = all(item["ok"] for item in per_ct)
    return CaseResult(
        case="application_sc",
        ok=ok,
        elapsed_sec=round(time.perf_counter() - started, 3),
        summary={
            "total_cell_types": len(per_ct),
            "passed_cell_types": sum(1 for item in per_ct if item["ok"]),
            "results": per_ct,
        },
    )


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser("Run full legacy-vs-unified result-level regression for benchmark+application")
    parser.add_argument("--config", default="revise/revise.yaml")
    parser.add_argument("--benchmark-sample-name", default="P2CRC/cut_part1")
    parser.add_argument("--application-sample-name", default="P2CRC")
    parser.add_argument("--application-data-root", default="raw_data/Real_application")
    parser.add_argument("--output-root", default="results_unified/full_regression_latest")
    parser.add_argument(
        "--sc-cell-types",
        default="T,Fibroblast,Mono_Macro",
        help="Comma separated Level1 cell types for application_sc regression",
    )
    parser.add_argument(
        "--report-file",
        default=None,
        help="Optional explicit report file path. Defaults to <output-root>/full_regression_report.json",
    )
    parser.add_argument(
        "--gene-panel-compare-cache",
        default=None,
        help="Optional cached compare_in_vs_all_panel_moranI.csv for gene_panel",
    )
    parser.add_argument(
        "--gene-dropout-compare-cache",
        default=None,
        help="Optional cached compare_in_vs_all_panel_moranI.csv for gene_dropout",
    )
    parser.add_argument(
        "--disable-auto-gene-cache",
        action="store_true",
        help="Disable auto-discovery of cached gene compare files under results_unified/",
    )
    return parser.parse_args()


def main() -> None:
    _require_revise_legacy()
    args = parse_args()
    output_root = Path(args.output_root)
    output_root.mkdir(parents=True, exist_ok=True)
    report_file = Path(args.report_file) if args.report_file else output_root / "full_regression_report.json"
    sc_cell_types = [x.strip() for x in args.sc_cell_types.split(",") if x.strip()]
    if not sc_cell_types:
        raise ValueError("--sc-cell-types cannot be empty")

    expected_gene_panel_obs = _infer_expected_obs_count(
        data_root="raw_data/Sim2Real-ST/gene_panel",
        sample_name=args.benchmark_sample_name,
        st_file="real_sc_ref.h5ad",
    )
    expected_gene_dropout_obs = _infer_expected_obs_count(
        data_root="raw_data/Sim2Real-ST/gene_dropout",
        sample_name=args.benchmark_sample_name,
        st_file="real_sc_ref.h5ad",
    )

    auto_discover_cache = not args.disable_auto_gene_cache
    gene_compare_cache = {
        "gene_panel": _resolve_gene_compare_cache(
            explicit_path=args.gene_panel_compare_cache,
            cf="gene_panel",
            sample_name=args.benchmark_sample_name,
            auto_discover=auto_discover_cache,
            expected_data_root="raw_data/Sim2Real-ST/gene_panel",
            expected_obs_count=expected_gene_panel_obs,
        ),
        "gene_dropout": _resolve_gene_compare_cache(
            explicit_path=args.gene_dropout_compare_cache,
            cf="gene_dropout",
            sample_name=args.benchmark_sample_name,
            auto_discover=auto_discover_cache,
            expected_data_root="raw_data/Sim2Real-ST/gene_dropout",
            expected_obs_count=expected_gene_dropout_obs,
        ),
    }
    print(
        json.dumps(
            {
                "gene_compare_cache": {
                    key: (str(value) if value else None) for key, value in gene_compare_cache.items()
                }
            },
            ensure_ascii=False,
        )
    )

    benchmark_result = _run_benchmark_regression(
        config_path=args.config,
        sample_name=args.benchmark_sample_name,
        output_root=output_root,
        gene_compare_cache=gene_compare_cache,
    )
    app_sp_result = _run_application_sp_regression(
        config_path=args.config,
        output_root=output_root,
        sample_name=args.application_sample_name,
        data_root=args.application_data_root,
    )
    app_sc_result = _run_application_sc_regression(
        config_path=args.config,
        output_root=output_root,
        sample_name=args.application_sample_name,
        data_root=args.application_data_root,
        cell_types=sc_cell_types,
    )

    results = [benchmark_result, app_sp_result, app_sc_result]
    report = {
        "ok": all(item.ok for item in results),
        "output_root": str(output_root),
        "gene_compare_cache": {key: (str(value) if value else None) for key, value in gene_compare_cache.items()},
        "results": [asdict(item) for item in results],
    }
    report_file.write_text(json.dumps(report, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(report, ensure_ascii=False, indent=2))
    if not report["ok"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
