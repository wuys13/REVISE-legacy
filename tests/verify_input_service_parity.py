#!/usr/bin/env python3
from __future__ import annotations

import argparse
from pathlib import Path
from typing import Dict, Iterable, Tuple

import numpy as np
import pandas as pd
from anndata import AnnData
from scipy import sparse

from revise.framework import REVISEPipeline


def _matrix_equal(left, right) -> bool:
    if sparse.issparse(left) or sparse.issparse(right):
        left_csr = left.tocsr() if sparse.issparse(left) else sparse.csr_matrix(left)
        right_csr = right.tocsr() if sparse.issparse(right) else sparse.csr_matrix(right)
        return (left_csr != right_csr).nnz == 0
    return np.array_equal(np.asarray(left), np.asarray(right))


def _frame_equal(left: pd.DataFrame, right: pd.DataFrame) -> bool:
    return left.equals(right)


def _compare_mapping(left: Dict, right: Dict, label: str) -> None:
    if set(left.keys()) != set(right.keys()):
        raise AssertionError(f"{label} keys differ: {sorted(left.keys())} != {sorted(right.keys())}")
    for key in sorted(left.keys()):
        left_value = left[key]
        right_value = right[key]
        if hasattr(left_value, "equals"):
            if not left_value.equals(right_value):
                raise AssertionError(f"{label}[{key!r}] differs")
        else:
            if not np.array_equal(np.asarray(left_value), np.asarray(right_value)):
                raise AssertionError(f"{label}[{key!r}] differs")


def assert_adata_equal(left: AnnData, right: AnnData, label: str) -> None:
    if left.shape != right.shape:
        raise AssertionError(f"{label} shape differs: {left.shape} != {right.shape}")
    if left.obs_names.tolist() != right.obs_names.tolist():
        raise AssertionError(f"{label} obs_names differ")
    if left.var_names.tolist() != right.var_names.tolist():
        raise AssertionError(f"{label} var_names differ")
    if not _matrix_equal(left.X, right.X):
        raise AssertionError(f"{label} X differs")
    if not _frame_equal(left.obs, right.obs):
        raise AssertionError(f"{label} obs differs")
    if not _frame_equal(left.var, right.var):
        raise AssertionError(f"{label} var differs")
    _compare_mapping(left.obsm, right.obsm, f"{label}.obsm")
    _compare_mapping(left.varm, right.varm, f"{label}.varm")


def assert_outputs_equal(left_svc, right_svc, label: str) -> None:
    left_outputs = dict(left_svc.artifacts.get("outputs", {}))
    right_outputs = dict(right_svc.artifacts.get("outputs", {}))
    if set(left_outputs.keys()) != set(right_outputs.keys()):
        raise AssertionError(f"{label} output keys differ")
    for key in sorted(left_outputs.keys()):
        assert_adata_equal(left_outputs[key], right_outputs[key], f"{label}.{key}")

    if set(left_svc.quality_metrics.keys()) != set(right_svc.quality_metrics.keys()):
        raise AssertionError(f"{label} quality metric keys differ")
    for key in sorted(left_svc.quality_metrics.keys()):
        if not left_svc.quality_metrics[key].equals(right_svc.quality_metrics[key]):
            raise AssertionError(f"{label} quality metric {key!r} differs")


class DirectH5ADInputService:
    """Baseline service that mimics the pre-service adapter reads."""

    @classmethod
    def from_context(cls, ctx):
        return cls()

    @staticmethod
    def read_st_adata(path):
        import revise.backend.adapters as adapters

        return adapters.sc.read_h5ad(path)

    @staticmethod
    def read_sc_ref_adata(path):
        import revise.backend.adapters as adapters

        return adapters.sc.read_h5ad(path)

    @staticmethod
    def read_real_adata(path):
        import revise.backend.adapters as adapters

        return adapters.sc.read_h5ad(path)


def _run_with_reader(
    *,
    output_root: Path,
    reader,
    profile: str,
    runtime_overrides: Dict[str, object],
    io_overrides: Dict[str, object],
    set_overrides: Iterable[str] = (),
):
    import revise.backend.adapters as adapters

    original_reader = adapters.REVISEInputService
    adapters.REVISEInputService = reader
    try:
        pipeline = REVISEPipeline(config_path="revise/revise.yaml")
        run_io = dict(io_overrides)
        run_io["output_root"] = str(output_root)
        return pipeline.run(
            profile=profile,
            runtime_overrides=runtime_overrides,
            io_overrides=run_io,
            set_overrides=list(set_overrides),
            dry_run=False,
        )
    finally:
        adapters.REVISEInputService = original_reader


def run_application_sst(output_root: Path) -> Tuple[object, object]:
    common_runtime = {"platform": "sST", "confounding": "spot_size", "seed": 42}
    common_io = {
        "data_root": "raw_data/visium_mouse_brain",
        "sample_name": "REVISEVisiumMouseBrain",
        "st_file": "ST_mouse_brain_prepared.h5ad",
        "sc_ref_file": "scRNA_mouse_brain_prepared.h5ad",
        "input_format": "h5ad",
        "save_outputs": False,
    }
    baseline = _run_with_reader(
        output_root=output_root / "application_sst_baseline",
        reader=DirectH5ADInputService,
        profile="application_sc_sst",
        runtime_overrides=common_runtime,
        io_overrides=common_io,
    )
    service = _run_with_reader(
        output_root=output_root / "application_sst_service",
        reader=__import__("revise.io").io.REVISEInputService,
        profile="application_sc_sst",
        runtime_overrides=common_runtime,
        io_overrides=common_io,
    )
    return baseline, service


def run_benchmark_sr(output_root: Path, sample_size: int) -> Tuple[object, object]:
    common_runtime = {"platform": "sim2real", "confounding": "spot_size", "seed": 42}
    common_io = {
        "data_root": "raw_data/Sim2Real-ST/spot_size",
        "sample_name": "P2CRC/cut_part1",
        "st_file": "xenium_spot.h5ad",
        "gt_svc_file": "selected_xenium.h5ad",
        "sc_ref_file": "real_sc_ref_all.h5ad",
        "spot_size": 50,
        "sample_size": sample_size,
        "input_format": "h5ad",
        "save_outputs": False,
    }
    baseline = _run_with_reader(
        output_root=output_root / "benchmark_sr_baseline",
        reader=DirectH5ADInputService,
        profile="benchmark_sr_spot_size",
        runtime_overrides=common_runtime,
        io_overrides=common_io,
    )
    service = _run_with_reader(
        output_root=output_root / "benchmark_sr_service",
        reader=__import__("revise.io").io.REVISEInputService,
        profile="benchmark_sr_spot_size",
        runtime_overrides=common_runtime,
        io_overrides=common_io,
    )
    return baseline, service


def main() -> None:
    parser = argparse.ArgumentParser("Verify input-service result parity")
    parser.add_argument("--output-root", default="results_unified/input_service_parity")
    parser.add_argument("--benchmark-sample-size", type=int, default=200)
    args = parser.parse_args()

    output_root = Path(args.output_root)
    output_root.mkdir(parents=True, exist_ok=True)

    app_baseline, app_service = run_application_sst(output_root)
    assert_outputs_equal(app_baseline, app_service, "application_sst")
    print("[OK] application_sst outputs are exactly identical")

    bench_baseline, bench_service = run_benchmark_sr(output_root, args.benchmark_sample_size)
    assert_outputs_equal(bench_baseline, bench_service, "benchmark_sr_spot_size")
    print("[OK] benchmark_sr_spot_size outputs and metrics are exactly identical")


if __name__ == "__main__":
    main()
