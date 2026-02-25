#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
import os
import tempfile

# Keep scientific stack cache writable in restricted environments.
os.environ.setdefault("NUMBA_CACHE_DIR", os.path.join(tempfile.gettempdir(), "numba_cache"))
os.environ.setdefault("NUMBA_DISABLE_JIT", "1")
os.environ.setdefault("MPLCONFIGDIR", os.path.join(tempfile.gettempdir(), "mpl_cache"))

from revise.framework import REVISEPipeline


def get_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser("REVISE application sp-SVC (unified interface wrapper)")
    parser.add_argument("--config", default="revise/revise.yaml", help="Path to unified config")
    parser.add_argument("--raw_data_path", required=True, type=str, help="Data root path")
    parser.add_argument("--sample_name", required=True, type=str, help="Sample name of datasets")
    parser.add_argument("--st_file", required=True, type=str, help="Spatial file name")
    parser.add_argument("--sc_ref_file", required=True, type=str, help="Single-cell reference file name")
    parser.add_argument("--patient_key", default="Patient", type=str, help="Patient key in sc_ref_file")
    parser.add_argument("--sample_size", default=None, type=int, help="Optional ST subsample size")
    parser.add_argument(
        "--save_path",
        default="results_unified/application_sp_SVC_case",
        type=str,
        help="Unified output root path",
    )
    parser.add_argument(
        "--legacy_mode",
        action="store_true",
        help="Write legacy-compatible output filenames (e.g. sp_SVC.h5ad)",
    )
    # Backward-compatible placeholder. Logging is now handled per run directory.
    parser.add_argument("--log_path", default="logs", type=str, help="(Deprecated) kept for compatibility")
    return parser.parse_args()


def main(args: argparse.Namespace) -> None:
    pipeline = REVISEPipeline(config_path=args.config)
    svc = pipeline.run(
        profile="application_sp",
        runtime_overrides={
            "platform": "hST",
            "confounding": "bin2cell",
            "legacy_mode": bool(args.legacy_mode),
        },
        io_overrides={
            "data_root": args.raw_data_path,
            "output_root": args.save_path,
            "sample_name": args.sample_name,
            "st_file": args.st_file,
            "sc_ref_file": args.sc_ref_file,
            "patient_key": args.patient_key,
            "sample_size": args.sample_size,
        },
        dry_run=False,
    )
    summary = svc.summary()
    summary["run_dir"] = svc.provenance.get("run_dir")
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    cli_args = get_args()
    main(cli_args)
    print(f"Finish sample_name: {cli_args.sample_name} .....")
