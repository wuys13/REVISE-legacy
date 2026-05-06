#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
import shutil
from pathlib import Path
from typing import List

from revise.framework import REVISEPipeline


def _parse_resolutions(value: str) -> List[float]:
    chunks = [chunk.strip() for chunk in value.replace(";", ",").split(",") if chunk.strip()]
    if not chunks:
        raise argparse.ArgumentTypeError("resolutions must contain at least one float value")
    try:
        return [float(chunk) for chunk in chunks]
    except ValueError as exc:
        raise argparse.ArgumentTypeError(f"invalid resolution list: {value}") from exc


def get_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser("Run sc-SVC reconstruction pipeline (unified interface wrapper)")
    parser.add_argument("--config", default="revise/revise.yaml", help="Path to unified config")
    parser.add_argument("--sample_name", required=True, help="Patient/sample ID")
    parser.add_argument("--data_type", required=True, help="Spatial file stem, e.g. Xenium or HD")
    parser.add_argument("--raw_data_path", required=True, help="Directory containing input h5ad files")
    parser.add_argument(
        "--save_path",
        default="output/sc_SVC_case",
        help="Unified output root directory",
    )
    parser.add_argument("--sc_ref_file", required=True, help="sc reference h5ad filename")
    parser.add_argument("--patient_key", default="Patient", help="Patient key in sc reference obs")
    parser.add_argument("--select_ct", required=True, help="Cell type (Level1) for local refinement")
    parser.add_argument("--cell_type_col", default="Level1", help="Cell type column name")
    parser.add_argument("--sub_cell_type_col", default="Level2", help="Sub-cell type column name")
    parser.add_argument("--st_min_transcripts", type=int, default=60, help="Min transcript counts per ST cell")
    parser.add_argument("--st_min_cells", type=int, default=100, help="Min ST cells per gene")
    parser.add_argument("--sc_min_cells", type=int, default=100, help="Min sc cells per gene")
    parser.add_argument(
        "--annotate_mode",
        default="pot",
        choices=["tacco", "pot"],
        help="Global annotation mode",
    )
    # Kept for backward compatibility; unified config locks OT hyperparameters.
    parser.add_argument("--annotate_pot_reg", type=float, default=0.1)
    parser.add_argument("--annotate_pot_reg_m", type=float, default=0.0)
    parser.add_argument("--annotate_pot_reg_type", type=str, default="entropy")
    parser.add_argument(
        "--resolutions",
        type=_parse_resolutions,
        default="0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9,1.0",
        help="Comma-separated Leiden resolutions",
    )
    parser.add_argument("--select_resolution", default=None, type=float, help="Forced Leiden resolution")
    parser.add_argument(
        "--legacy_mode",
        action="store_true",
        help="Write legacy-compatible output filenames (sc_SVC_expr.h5ad/sc_SVC_spatial.h5ad)",
    )
    # Backward-compatible placeholder. Unified pipeline already persists outputs.
    parser.add_argument("--save_adata_flag", action="store_true", help="(Deprecated) kept for compatibility")
    return parser.parse_args()


def _build_set_overrides(args: argparse.Namespace) -> List[str]:
    set_overrides: List[str] = [
        f"annotate.mode={args.annotate_mode}",
        f"preprocess.st_min_transcripts={args.st_min_transcripts}",
        f"preprocess.st_min_cells={args.st_min_cells}",
        f"preprocess.sc_min_cells={args.sc_min_cells}",
        f"sc.select_ct={args.select_ct}",
        f"sc.resolutions={json.dumps(list(args.resolutions))}",
        f"columns.cell_type_col={args.cell_type_col}",
        f"columns.sub_cell_type_col={args.sub_cell_type_col}",
    ]
    if args.select_resolution is not None:
        set_overrides.append(f"sc.select_resolution={args.select_resolution}")
    return set_overrides


def _first_existing(paths: List[Path], label: str) -> Path:
    for path in paths:
        if path.exists():
            return path
    searched = ", ".join(str(path) for path in paths)
    raise FileNotFoundError(f"{label} output was not found; searched: {searched}")


def _publish_notebook_outputs(args: argparse.Namespace, run_dir: str | None) -> dict[str, str]:
    if not run_dir:
        raise RuntimeError("pipeline finished without a run_dir")

    run_path = Path(run_dir)
    expr_src = _first_existing(
        [
            run_path / "sc_SVC_expr.h5ad",
            run_path / "artifacts" / "sc_svc_expr.h5ad",
        ],
        "sc-SVC expression",
    )
    spatial_src = _first_existing(
        [
            run_path / "sc_SVC_spatial.h5ad",
            run_path / "artifacts" / "sc_svc_spatial.h5ad",
        ],
        "sc-SVC spatial",
    )

    dst_dir = Path(args.save_path) / f"{args.sample_name}_{args.data_type}" / args.select_ct
    dst_dir.mkdir(parents=True, exist_ok=True)
    expr_dst = dst_dir / "sc_SVC_expr.h5ad"
    spatial_dst = dst_dir / "sc_SVC_spatial.h5ad"
    shutil.copy2(expr_src, expr_dst)
    shutil.copy2(spatial_src, spatial_dst)
    return {
        "sc_SVC_expr": str(expr_dst),
        "sc_SVC_spatial": str(spatial_dst),
    }


def main(args: argparse.Namespace) -> None:
    if (
        args.annotate_pot_reg != 0.1
        or args.annotate_pot_reg_m != 0.0
        or args.annotate_pot_reg_type != "entropy"
    ):
        print(
            "Warning: annotate_pot_reg/annotate_pot_reg_m/annotate_pot_reg_type are ignored "
            "because OT hyperparameters are locked in unified config."
        )
    if args.save_adata_flag:
        print("Info: save_adata_flag is kept for compatibility; unified pipeline already saves outputs.")

    st_file = f"{args.data_type}.h5ad"
    pipeline = REVISEPipeline(config_path=args.config)
    svc = pipeline.run(
        profile="application_sc",
        runtime_overrides={
            "platform": "iST",
            "confounding": "segmentation",
            "legacy_mode": bool(args.legacy_mode),
        },
        io_overrides={
            "data_root": args.raw_data_path,
            "output_root": args.save_path,
            "sample_name": args.sample_name,
            "st_file": st_file,
            "sc_ref_file": args.sc_ref_file,
            "patient_key": args.patient_key,
        },
        set_overrides=_build_set_overrides(args),
        dry_run=False,
    )
    summary = svc.summary()
    summary["run_dir"] = svc.provenance.get("run_dir")
    summary["notebook_outputs"] = _publish_notebook_outputs(args, summary["run_dir"])
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    cli_args = get_args()
    main(cli_args)
    print(f"Finish sample_name: {cli_args.sample_name} .....")
