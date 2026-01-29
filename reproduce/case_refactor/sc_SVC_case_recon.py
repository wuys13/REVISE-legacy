from __future__ import annotations

import argparse
import os
from typing import Optional, Sequence

import numpy as np
import scanpy as sc
import scipy.sparse as sp

from revise.application import ScSVC
from revise.conf.application_sc_conf import ApplicationScConf
from revise.tools.log import Logger


def _parse_resolutions(value: str) -> Sequence[float]:
    chunks = [chunk.strip() for chunk in value.replace(";", ",").split(",") if chunk.strip()]
    if not chunks:
        raise argparse.ArgumentTypeError("resolutions must contain at least one float value")
    try:
        return [float(chunk) for chunk in chunks]
    except ValueError as exc:
        raise argparse.ArgumentTypeError(f"invalid resolution list: {value}") from exc


def _build_output_dir(output_root: str, patient_id: str, data_type: str, select_ct: str) -> str:
    return os.path.join(output_root, f"{patient_id}_{data_type}", select_ct)


def run_pipeline(args: argparse.Namespace) -> None:
    output_dir = _build_output_dir(args.output_root, args.patient_id, args.data_type, args.select_ct)
    os.makedirs(output_dir, exist_ok=True)

    config = ApplicationScConf(
        sample_name=args.patient_id,
        raw_data_path=args.raw_data_path,
        result_root_path=output_dir,
        cell_type_col=args.cell_type_col,
        confidence_col="Confidence",
        unknown_key="Unknown",
        st_file=f"{args.data_type}.h5ad",
        sc_ref_file=args.sc_ref_file,
        prep_st_min_counts=args.st_min_transcripts,
        prep_st_min_cells=args.st_min_cells,
        prep_sc_min_cells=args.sc_min_cells,
    )

    logger = Logger(name="run.log", log_file=os.path.join(output_dir, "application_sc.log")).get_logger()
    logger.info("Loading spatial data from %s", config.st_file_path)
    adata_sp = sc.read(config.st_file_path)
    if "transcript_counts" not in adata_sp.obs:
        x_mat = adata_sp.X
        if sp.issparse(x_mat):
            transcript_counts = np.asarray(x_mat.sum(axis=1)).ravel()
        else:
            transcript_counts = np.asarray(x_mat.sum(axis=1)).ravel()
        adata_sp.obs["transcript_counts"] = transcript_counts
    adata_sp = adata_sp[adata_sp.obs["transcript_counts"] >= args.st_min_transcripts, :]
    if adata_sp.n_obs == 0:
        raise ValueError("No spatial cells remain after transcript filtering")
    sc.pp.filter_genes(adata_sp, min_cells=args.st_min_cells)
    if adata_sp.n_vars == 0:
        raise ValueError("No spatial genes remain after min_cells filtering")

    logger.info(f"Loading sc reference data from {config.sc_ref_file_path}")
    adata_sc = sc.read(config.sc_ref_file_path)
    if "Patient" not in adata_sc.obs:
        raise KeyError("Patient not found in sc reference AnnData obs")
    adata_sc = adata_sc[adata_sc.obs["Patient"] == args.patient_id, :]
    if adata_sc.n_obs == 0:
        raise ValueError(f"No sc reference cells found for patient_id={args.patient_id}")
    required_cols = ["Level1", "Level2"]
    missing = [col for col in required_cols if col not in adata_sc.obs]
    if missing:
        raise KeyError(f"Missing required sc reference obs columns: {missing}")
    adata_sc.obs = adata_sc.obs.loc[:, required_cols].copy()
    sc.pp.filter_genes(adata_sc, min_cells=args.sc_min_cells)
    if adata_sc.n_vars == 0:
        raise ValueError("No sc reference genes remain after min_cells filtering")
    adata_sc.obs["Level1"] = adata_sc.obs["Level1"].replace({"Mono/Macro": "Mono_Macro"})

    logger.info("Aligning genes between spatial and sc reference data")
    overlap_genes = adata_sp.var_names.intersection(adata_sc.var_names)
    if overlap_genes.empty:
        raise ValueError("No overlapping genes between spatial and sc reference data")
    adata_sp = adata_sp[:, overlap_genes]

    sc_svc = ScSVC(adata_sp, adata_sc, config, logger)
    sc_svc.global_anchoring()

    resolutions = (
        [float(args.select_resolution)]
        if args.select_resolution is not None
        else list(args.resolutions)
    )

    logger.info("Begin local cluster: %s", args.select_ct)
    sc_svc_spatial, sc_svc_expr = sc_svc.local_refinement(
        args.select_ct,
        args.sub_cell_type_col,
        resolutions,
        select_res=args.select_res,
    )

    sc_svc_spatial.write(os.path.join(output_dir, "sc_SVC_spatial.h5ad"))
    sc_svc_expr.write(os.path.join(output_dir, "sc_SVC_expr.h5ad"))
    logger.info(f"Done. Outputs written to {output_dir}")


def parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Run sc-SVC reconstruction pipeline.")
    parser.add_argument("--patient-id", help="Patient/sample ID used to subset sc reference data.")
    parser.add_argument("--data-type", help="Spatial data type used in file naming (e.g., Xenium/Visium).")
    parser.add_argument("--raw-data-path", help="Directory containing `{patient_id}_{data_type}.h5ad` and sc reference file.")
    parser.add_argument("--output-root", help="Root directory for output.")
    parser.add_argument("--sc-ref-file", help="sc reference h5ad filename.")
    parser.add_argument("--select-ct", help="Cell type (Level1) for local refinement.")
    parser.add_argument("--cell-type-col", default="Level1", help="Cell type column name for global annotation.")
    parser.add_argument("--sub-cell-type-col", default="Level2", help="Sub-cell type column name for local refinement.")
    parser.add_argument("--st-min-transcripts", type=int, default=60, help="Minimum transcript counts per spatial cell.")
    parser.add_argument("--st-min-cells", type=int, default=100, help="Minimum spatial cells per gene.")
    parser.add_argument("--sc-min-cells", type=int, default=100, help="Minimum sc reference cells per gene.")
    parser.add_argument(
        "--resolutions",
        type=_parse_resolutions,
        default="0.6,0.7,0.8",
        help="Leiden resolutions for local clustering, comma-separated (e.g., 0.6,0.7,0.8).",
    )
    parser.add_argument("--select-resolution", type=str, default=None, help="Specific leiden resolutions for local clustering")
    parser.add_argument(
        "--select-res",
        type=float,
        default=None,
        help="Optional fixed resolution to use; leave empty to auto-select best.",
    )
    return parser.parse_args(argv)


def main(argv: Optional[Sequence[str]] = None) -> None:
    args = parse_args(argv)
    run_pipeline(args)


if __name__ == "__main__":
    main()
