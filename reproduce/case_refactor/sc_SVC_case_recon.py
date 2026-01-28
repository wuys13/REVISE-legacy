from __future__ import annotations

import argparse
import os
from dataclasses import dataclass
from typing import Optional, Sequence

import scanpy as sc

from revise.application import ScSVC
from revise.conf.application_sc_conf import ApplicationScConf
from revise.tools.log import Logger


@dataclass(frozen=True)
class RunConfig:
    patient_id: str
    data_type: str
    raw_data_path: str
    output_root: str
    sc_ref_file: str
    select_ct: str
    cell_type_col: str
    sub_cell_type_col: str
    st_min_transcripts: int
    st_min_cells: int
    sc_min_cells: int
    resolutions: Sequence[float]
    select_res: Optional[float]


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


def _load_spatial(adata_path: str, min_transcripts: int, min_cells: int) -> sc.AnnData:
    adata = sc.read(adata_path)
    if "transcript_counts" not in adata.obs:
        raise KeyError("transcript_counts not found in spatial AnnData obs")
    adata = adata[adata.obs["transcript_counts"] >= min_transcripts, :]
    if adata.n_obs == 0:
        raise ValueError("No spatial cells remain after transcript filtering")
    sc.pp.filter_genes(adata, min_cells=min_cells)
    if adata.n_vars == 0:
        raise ValueError("No spatial genes remain after min_cells filtering")
    return adata


def _load_sc_reference(adata_path: str, patient_id: str, min_cells: int) -> sc.AnnData:
    adata = sc.read(adata_path)
    if "Patient" not in adata.obs:
        raise KeyError("Patient not found in sc reference AnnData obs")
    adata = adata[adata.obs["Patient"] == patient_id, :]
    if adata.n_obs == 0:
        raise ValueError(f"No sc reference cells found for patient_id={patient_id}")
    required_cols = ["Level1", "Level2"]
    missing = [col for col in required_cols if col not in adata.obs]
    if missing:
        raise KeyError(f"Missing required sc reference obs columns: {missing}")
    adata.obs = adata.obs.loc[:, required_cols].copy()
    sc.pp.filter_genes(adata, min_cells=min_cells)
    if adata.n_vars == 0:
        raise ValueError("No sc reference genes remain after min_cells filtering")
    adata.obs["Level1"] = adata.obs["Level1"].replace({"Mono/Macro": "Mono_Macro"})
    return adata


def _align_genes(adata_sp: sc.AnnData, adata_sc: sc.AnnData) -> sc.AnnData:
    overlap_genes = adata_sp.var_names.intersection(adata_sc.var_names)
    if overlap_genes.empty:
        raise ValueError("No overlapping genes between spatial and sc reference data")
    return adata_sp[:, overlap_genes]


def run_pipeline(cfg: RunConfig) -> None:
    output_dir = _build_output_dir(cfg.output_root, cfg.patient_id, cfg.data_type, cfg.select_ct)
    os.makedirs(output_dir, exist_ok=True)

    config = ApplicationScConf(
        sample_name=cfg.patient_id,
        raw_data_path=cfg.raw_data_path,
        result_root_path=output_dir,
        cell_type_col=cfg.cell_type_col,
        confidence_col="Confidence",
        unknown_key="Unknown",
        st_file=f"{cfg.data_type}.h5ad",
        sc_ref_file=cfg.sc_ref_file,
        prep_st_min_counts=cfg.st_min_transcripts,
        prep_st_min_cells=cfg.st_min_cells,
        prep_sc_min_cells=cfg.sc_min_cells,
    )

    logger = Logger(name="run.log", log_file=os.path.join(output_dir, "application_sc.log")).get_logger()
    logger.info("Loading spatial data from %s", config.st_file_path)
    adata_sp = _load_spatial(config.st_file_path, cfg.st_min_transcripts, cfg.st_min_cells)

    logger.info("Loading sc reference data from %s", config.sc_ref_file_path)
    adata_sc = _load_sc_reference(config.sc_ref_file_path, cfg.patient_id, cfg.sc_min_cells)

    logger.info("Aligning genes between spatial and sc reference data")
    adata_sp = _align_genes(adata_sp, adata_sc)

    sc_svc = ScSVC(adata_sp, adata_sc, config, logger)
    sc_svc.global_anchoring()

    logger.info("Begin local cluster: %s", cfg.select_ct)
    sc_svc_spatial, sc_svc_expr = sc_svc.local_refinement(
        cfg.select_ct,
        cfg.sub_cell_type_col,
        list(cfg.resolutions),
        select_res=cfg.select_res,
    )

    sc_svc_spatial.write(os.path.join(output_dir, "sc_SVC_spatial.h5ad"))
    sc_svc_expr.write(os.path.join(output_dir, "sc_SVC_expr.h5ad"))
    logger.info("Done. Outputs written to %s", output_dir)


def parse_args(argv: Optional[Sequence[str]] = None) -> RunConfig:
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
    parser.add_argument(
        "--select-res",
        type=float,
        default=None,
        help="Optional fixed resolution to use; leave empty to auto-select best.",
    )
    args = parser.parse_args(argv)
    return RunConfig(
        patient_id=args.patient_id,
        data_type=args.data_type,
        raw_data_path=args.raw_data_path,
        output_root=args.output_root,
        sc_ref_file=args.sc_ref_file,
        select_ct=args.select_ct,
        cell_type_col=args.cell_type_col,
        sub_cell_type_col=args.sub_cell_type_col,
        st_min_transcripts=args.st_min_transcripts,
        st_min_cells=args.st_min_cells,
        sc_min_cells=args.sc_min_cells,
        resolutions=args.resolutions,
        select_res=args.select_res,
    )


def main(argv: Optional[Sequence[str]] = None) -> None:
    cfg = parse_args(argv)
    run_pipeline(cfg)


if __name__ == "__main__":
    main()
