#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
from typing import Dict, List

from revise.framework import REVISEPipeline
from revise.utils import set_global_seed

# Base settings aligned with Sim2Real-ST benchmark convention.
SEG_METHODS = ["seg_1", "seg_2", "seg_3", "seg_4"]
BIN2CELL_METHODS = ["bin2cell"]
BATCH_NUMS = [1, 2, 3, 4]
SPOT_SIZES = [20, 50, 100, 200]


def get_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser("REVISE benchmark (unified interface wrapper)")
    parser.add_argument(
        "--cf",
        required=True,
        type=str,
        help="Confounding factor: segmentation/bin2cell/batch_effect/spot_size/gene_panel/gene_dropout",
    )
    parser.add_argument("--raw_data_path", required=True, type=str, help="Benchmark data root path")
    parser.add_argument("--sample_name", required=True, type=str, help="Sample name (e.g. P2CRC/cut_part1)")
    parser.add_argument("--task", required=True, type=str, help="Benchmark task directory name")
    parser.add_argument("--st_file", type=str, help="ST file name (required for segmentation/bin2cell)")
    parser.add_argument("--gt_svc_file", type=str, help="Ground-truth SVC file name (required for segmentation/bin2cell)")
    parser.add_argument("--sc_ref_file", type=str, help="sc reference file name (required for segmentation/bin2cell)")
    parser.add_argument("--save_path", default="results_unified", type=str, help="Output root")
    parser.add_argument("--log_path", default="logs", type=str, help="(Deprecated) kept for compatibility")
    parser.add_argument("--sample_size", type=int, default=None, help="Optional subsample size")
    parser.add_argument("--config", default="revise/revise.yaml", help="Path to unified config")
    parser.add_argument("--seed", type=int, default=42, help="Base random seed for reproducibility")
    parser.add_argument(
        "--seed_scope",
        type=str,
        choices=["process", "run"],
        default=None,
        help="Seed once for the whole script (`process`) or reset per case (`run`)",
    )
    return parser.parse_args()


def _run_case(
    pipeline: REVISEPipeline,
    *,
    profile: str,
    confounding: str,
    io_overrides: Dict[str, object],
    runtime_seed: int | None,
) -> Dict[str, object]:
    try:
        runtime_cfg = {
            "platform": "sim2real",
            "confounding": confounding,
        }
        set_overrides: List[str] = []
        if runtime_seed is None:
            # merge_unified_config ignores None runtime overrides, so use
            # dotted-key override to explicitly disable per-run reseeding.
            set_overrides.append("runtime.seed=null")
        else:
            runtime_cfg["seed"] = runtime_seed
        svc = pipeline.run(
            profile=profile,
            runtime_overrides=runtime_cfg,
            io_overrides=io_overrides,
            set_overrides=set_overrides,
            dry_run=False,
        )
        summary = svc.summary()
        return {
            "ok": True,
            "profile": profile,
            "run_dir": svc.provenance.get("run_dir"),
            "summary": summary,
            "error": None,
        }
    except Exception as exc:  # pragma: no cover - wrapper behavior
        return {
            "ok": False,
            "profile": profile,
            "run_dir": None,
            "summary": None,
            "error": f"{type(exc).__name__}: {exc}",
        }


def _base_io(args: argparse.Namespace) -> Dict[str, object]:
    data_root = os.path.join(args.raw_data_path, args.task)
    output_root = os.path.join(args.save_path, args.task)
    io_cfg: Dict[str, object] = {
        "data_root": data_root,
        "output_root": output_root,
        "sample_name": args.sample_name,
    }
    if args.sample_size is not None:
        io_cfg["sample_size"] = args.sample_size
    return io_cfg


def _append_result(results: List[Dict[str, object]], tag: str, run_result: Dict[str, object]) -> None:
    item = {"tag": tag}
    item.update(run_result)
    results.append(item)
    status = "OK" if run_result["ok"] else "FAIL"
    print(f"[{status}] {tag} -> {run_result.get('run_dir') or run_result.get('error')}")


def _discover_spot_sizes(*, data_root: str, sample_name: str, st_file: str) -> List[int]:
    sample_root = Path(data_root) / sample_name
    sizes: List[int] = []
    for spot_dir in sorted(sample_root.glob("spot_*")):
        if not spot_dir.is_dir():
            continue
        suffix = spot_dir.name.removeprefix("spot_")
        if not suffix.isdigit():
            continue
        if (spot_dir / st_file).exists():
            sizes.append(int(suffix))
    return sorted(set(sizes)) or list(SPOT_SIZES)


def _batch_spec(batch_num: int) -> tuple[str, str]:
    if batch_num == 1:
        return "selected_xenium.h5ad", "selected_xenium.h5ad"
    if batch_num == 2:
        return "selected_xenium.h5ad", "real_sc_ref_part.h5ad"
    if batch_num == 3:
        return "selected_xenium.h5ad", "real_sc_ref_all.h5ad"
    if batch_num == 4:
        return "selected_xenium.h5ad", "real_sc_ref_others.h5ad"
    raise NotImplementedError(f"batch_num {batch_num} not implemented")


def _resolve_seed_scope(args: argparse.Namespace) -> str:
    if args.seed_scope is not None:
        return args.seed_scope
    # Keep benchmark wrapper parity: seed once for the full script unless the
    # caller explicitly requests per-run reseeding.
    return "process"


def main(args: argparse.Namespace) -> None:
    pipeline = REVISEPipeline(config_path=args.config)
    results: List[Dict[str, object]] = []
    base_io = _base_io(args)
    seed_scope = _resolve_seed_scope(args)
    runtime_seed = args.seed if seed_scope == "run" else None
    if seed_scope == "process" and args.seed is not None:
        set_global_seed(seed=args.seed, deterministic=True)

    if args.cf == "segmentation":
        st_file = args.st_file or "xenium_spot.h5ad"
        gt_svc_file = args.gt_svc_file or "selected_xenium.h5ad"
        sc_ref_file = args.sc_ref_file or "real_sc_ref.h5ad"
        for seg_method in SEG_METHODS:
            io_cfg = dict(base_io)
            io_cfg.update(
                {
                    "st_file": st_file,
                    "gt_svc_file": gt_svc_file,
                    "sc_ref_file": sc_ref_file,
                    "seg_method": seg_method,
                }
            )
            run_result = _run_case(
                pipeline,
                profile="benchmark_seg",
                confounding="segmentation",
                io_overrides=io_cfg,
                runtime_seed=runtime_seed,
            )
            _append_result(results, f"segmentation:{seg_method}", run_result)

    elif args.cf == "bin2cell":
        st_file = args.st_file or "xenium_spot.h5ad"
        gt_svc_file = args.gt_svc_file or "selected_xenium.h5ad"
        sc_ref_file = args.sc_ref_file or "real_sc_ref.h5ad"
        for seg_method in BIN2CELL_METHODS:
            io_cfg = dict(base_io)
            io_cfg.update(
                {
                    "st_file": st_file,
                    "gt_svc_file": gt_svc_file,
                    "sc_ref_file": sc_ref_file,
                    "seg_method": seg_method,
                }
            )
            run_result = _run_case(
                pipeline,
                profile="benchmark_bin2cell",
                confounding="bin2cell",
                io_overrides=io_cfg,
                runtime_seed=runtime_seed,
            )
            _append_result(results, f"bin2cell:{seg_method}", run_result)

    elif args.cf == "batch_effect":
        st_file = args.st_file or "xenium_spot.h5ad"
        spot_sizes = _discover_spot_sizes(
            data_root=str(base_io["data_root"]),
            sample_name=args.sample_name,
            st_file=st_file,
        )
        for spot_size in spot_sizes:
            for batch_num in BATCH_NUMS:
                gt_svc_file, sc_ref_file = _batch_spec(batch_num)
                io_cfg = dict(base_io)
                io_cfg.update(
                    {
                        "st_file": st_file,
                        "gt_svc_file": gt_svc_file,
                        "sc_ref_file": sc_ref_file,
                        "spot_size": spot_size,
                    }
                )
                run_result = _run_case(
                    pipeline,
                    profile="benchmark_sr_batch",
                    confounding="batch_effect",
                    io_overrides=io_cfg,
                    runtime_seed=runtime_seed,
                )
                _append_result(results, f"batch_effect:{spot_size}_{batch_num}", run_result)

    elif args.cf == "spot_size":
        batch_num = 3
        gt_svc_file = "selected_xenium.h5ad"
        sc_ref_file = "real_sc_ref_all.h5ad"
        for spot_size in SPOT_SIZES:
            io_cfg = dict(base_io)
            io_cfg.update(
                {
                    "st_file": "xenium_spot.h5ad",
                    "gt_svc_file": gt_svc_file,
                    "sc_ref_file": sc_ref_file,
                    "spot_size": spot_size,
                }
            )
            run_result = _run_case(
                pipeline,
                profile="benchmark_sr_spot_size",
                confounding="spot_size",
                io_overrides=io_cfg,
                runtime_seed=runtime_seed,
            )
            _append_result(results, f"spot_size:{spot_size}_{batch_num}", run_result)

    elif args.cf == "gene_panel":
        io_cfg = dict(base_io)
        io_cfg.update(
            {
                "st_file": "selected_xenium.h5ad",
                "gt_svc_file": "selected_xenium.h5ad",
                "sc_ref_file": "real_sc_ref.h5ad",
            }
        )
        run_result = _run_case(
            pipeline,
            profile="benchmark_impute_panel",
            confounding="gene_panel",
            io_overrides=io_cfg,
            runtime_seed=runtime_seed,
        )
        _append_result(results, "gene_panel", run_result)

    elif args.cf == "gene_dropout":
        io_cfg = dict(base_io)
        io_cfg.update(
            {
                "st_file": "selected_xenium.h5ad",
                "gt_svc_file": "selected_xenium.h5ad",
                "sc_ref_file": "real_sc_ref.h5ad",
            }
        )
        run_result = _run_case(
            pipeline,
            profile="benchmark_impute_dropout",
            confounding="gene_dropout",
            io_overrides=io_cfg,
            runtime_seed=runtime_seed,
        )
        _append_result(results, "gene_dropout", run_result)

    else:
        raise NotImplementedError(f"Unsupported cf: {args.cf}")

    report = {
        "cf": args.cf,
        "sample_name": args.sample_name,
        "task": args.task,
        "seed": args.seed,
        "seed_scope": seed_scope,
        "ok": all(item["ok"] for item in results),
        "total_runs": len(results),
        "passed_runs": sum(1 for item in results if item["ok"]),
        "results": results,
    }
    print(json.dumps(report, ensure_ascii=False, indent=2))
    if not report["ok"]:
        raise SystemExit(1)


if __name__ == "__main__":
    cli_args = get_args()
    print(cli_args)
    main(cli_args)
    print("Done:", cli_args.cf)
