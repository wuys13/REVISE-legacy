from __future__ import annotations

import argparse
import json
import os
import tempfile
import time
from dataclasses import asdict
from dataclasses import dataclass
from pathlib import Path
from typing import Dict
from typing import List
from typing import Optional

# Keep scanpy/numba/matplotlib cache paths writable in restricted terminals.
os.environ.setdefault("NUMBA_CACHE_DIR", os.path.join(tempfile.gettempdir(), "numba_cache"))
os.environ.setdefault("NUMBA_DISABLE_JIT", "1")
os.environ.setdefault("MPLCONFIGDIR", os.path.join(tempfile.gettempdir(), "mpl_cache"))

from revise.framework import REVISEPipeline


@dataclass
class BenchmarkCase:
    case_id: str
    profile: str
    runtime_overrides: Dict[str, object]
    io_overrides: Dict[str, object]
    set_overrides: Optional[List[str]] = None


@dataclass
class BenchmarkCaseResult:
    case_id: str
    ok: bool
    elapsed_sec: float
    run_dir: Optional[str]
    artifact_files: List[str]
    metric_files: List[str]
    error: Optional[str]


def _build_route_cases(
    *,
    patient: str,
    part: str,
    output_root: str,
    sample_size: Optional[int],
) -> List[BenchmarkCase]:
    sample_name = f"{patient}/{part}"
    return [
        BenchmarkCase(
            case_id="sim2real_segmentation",
            profile="benchmark_seg",
            runtime_overrides={"platform": "sim2real", "confounding": "segmentation", "legacy_mode": True},
            io_overrides={
                "data_root": "raw_data/Sim2Real-ST/segmentation",
                "output_root": output_root,
                "sample_name": sample_name,
                "st_file": "xenium_spot.h5ad",
                "gt_svc_file": "selected_xenium.h5ad",
                "sc_ref_file": "real_sc_ref.h5ad",
                "seg_method": "seg_1",
                "sample_size": sample_size,
            },
        ),
        BenchmarkCase(
            case_id="sim2real_bin2cell",
            profile="benchmark_bin2cell",
            runtime_overrides={"platform": "sim2real", "confounding": "bin2cell", "legacy_mode": True},
            io_overrides={
                "data_root": "raw_data/Sim2Real-ST/bin2cell",
                "output_root": output_root,
                "sample_name": sample_name,
                "st_file": "xenium_spot.h5ad",
                "gt_svc_file": "selected_xenium.h5ad",
                "sc_ref_file": "real_sc_ref.h5ad",
                "seg_method": "bin2cell",
                "sample_size": sample_size,
            },
        ),
        BenchmarkCase(
            case_id="sim2real_batch_effect",
            profile="benchmark_sr_batch",
            runtime_overrides={"platform": "sim2real", "confounding": "batch_effect", "legacy_mode": True},
            io_overrides={
                "data_root": "raw_data/Sim2Real-ST/batch_effect",
                "output_root": output_root,
                "sample_name": sample_name,
                "st_file": "xenium_spot.h5ad",
                "gt_svc_file": "selected_xenium.h5ad",
                "sc_ref_file": "real_sc_ref_all.h5ad",
                "spot_size": 50,
                "sample_size": sample_size,
            },
        ),
        BenchmarkCase(
            case_id="sim2real_spot_size",
            profile="benchmark_sr_spot_size",
            runtime_overrides={"platform": "sim2real", "confounding": "spot_size", "legacy_mode": True},
            io_overrides={
                "data_root": "raw_data/Sim2Real-ST/spot_size",
                "output_root": output_root,
                "sample_name": sample_name,
                "st_file": "xenium_spot.h5ad",
                "gt_svc_file": "selected_xenium.h5ad",
                "sc_ref_file": "real_sc_ref_all.h5ad",
                "spot_size": 50,
                "sample_size": sample_size,
            },
        ),
        BenchmarkCase(
            case_id="sim2real_gene_panel",
            profile="benchmark_impute_panel",
            runtime_overrides={"platform": "sim2real", "confounding": "gene_panel", "legacy_mode": True},
            io_overrides={
                "data_root": "raw_data/Sim2Real-ST/gene_panel",
                "output_root": output_root,
                "sample_name": sample_name,
                "st_file": "selected_xenium.h5ad",
                "gt_svc_file": "selected_xenium.h5ad",
                "sc_ref_file": "real_sc_ref.h5ad",
                "sample_size": sample_size,
            },
        ),
        BenchmarkCase(
            case_id="sim2real_gene_dropout",
            profile="benchmark_impute_dropout",
            runtime_overrides={"platform": "sim2real", "confounding": "gene_dropout", "legacy_mode": True},
            io_overrides={
                "data_root": "raw_data/Sim2Real-ST/gene_dropout",
                "output_root": output_root,
                "sample_name": sample_name,
                "st_file": "selected_xenium.h5ad",
                "gt_svc_file": "selected_xenium.h5ad",
                "sc_ref_file": "real_sc_ref.h5ad",
                "sample_size": sample_size,
            },
        ),
    ]


def _discover_files(run_dir: Optional[str]) -> tuple[List[str], List[str]]:
    if not run_dir:
        return [], []
    root = Path(run_dir)
    if not root.exists():
        return [], []
    artifact_files = sorted(str(p.relative_to(root)) for p in root.rglob("*.h5ad"))
    metric_files = sorted(str(p.relative_to(root)) for p in root.rglob("*metrics_normalized.csv"))
    return artifact_files, metric_files


def _run_case(pipeline: REVISEPipeline, case: BenchmarkCase) -> BenchmarkCaseResult:
    start = time.perf_counter()
    try:
        svc = pipeline.run(
            profile=case.profile,
            runtime_overrides=case.runtime_overrides,
            io_overrides=case.io_overrides,
            set_overrides=case.set_overrides or [],
            dry_run=False,
        )
        run_dir = svc.provenance.get("run_dir")
        artifact_files, metric_files = _discover_files(run_dir)
        ok = bool(run_dir and len(artifact_files) > 0)
        return BenchmarkCaseResult(
            case_id=case.case_id,
            ok=ok,
            elapsed_sec=round(time.perf_counter() - start, 3),
            run_dir=run_dir,
            artifact_files=artifact_files,
            metric_files=metric_files,
            error=None if ok else "run finished but no h5ad artifact was found",
        )
    except Exception as exc:  # pragma: no cover
        return BenchmarkCaseResult(
            case_id=case.case_id,
            ok=False,
            elapsed_sec=round(time.perf_counter() - start, 3),
            run_dir=None,
            artifact_files=[],
            metric_files=[],
            error=f"{type(exc).__name__}: {exc}",
        )


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser("Validate all Sim2Real benchmark routes in unified framework")
    parser.add_argument("--config", default="revise/revise.yaml")
    parser.add_argument("--patient", default="P2CRC")
    parser.add_argument("--part", default="cut_part1")
    parser.add_argument("--output-root", default="results_unified/benchmark_repro_all")
    parser.add_argument(
        "--sample-size",
        type=int,
        default=800,
        help="Optional benchmark subsample size for faster reproducibility checks",
    )
    parser.add_argument(
        "--report-file",
        default=None,
        help="Optional report path. Defaults to <output-root>/benchmark_repro_report.json",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    Path(args.output_root).mkdir(parents=True, exist_ok=True)
    report_file = Path(args.report_file) if args.report_file else Path(args.output_root) / "benchmark_repro_report.json"

    pipeline = REVISEPipeline(config_path=args.config)
    cases = _build_route_cases(
        patient=args.patient,
        part=args.part,
        output_root=args.output_root,
        sample_size=args.sample_size,
    )
    results = [_run_case(pipeline, c) for c in cases]

    report = {
        "ok": all(r.ok for r in results),
        "patient": args.patient,
        "part": args.part,
        "total_cases": len(results),
        "passed_cases": sum(1 for r in results if r.ok),
        "results": [asdict(r) for r in results],
    }
    report_file.write_text(json.dumps(report, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(report, ensure_ascii=False, indent=2))

    if not report["ok"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
