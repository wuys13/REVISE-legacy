#!/usr/bin/env python3
"""Timed runner for SMI/CosMx-SMI-REVISE_spSVC.ipynb.

This keeps the notebook logic intact while replacing machine-specific
absolute paths with paths relative to this SMI directory.
"""

from __future__ import annotations

import argparse
import contextlib
import faulthandler
import logging
import os
import resource
import sys
import threading
import time
import traceback
from datetime import datetime
from pathlib import Path


class Tee:
    def __init__(self, *streams):
        self.streams = streams

    def write(self, data):
        for stream in self.streams:
            stream.write(data)
            stream.flush()

    def flush(self):
        for stream in self.streams:
            stream.flush()


def max_rss_gb() -> float:
    # Linux reports ru_maxrss in KiB.
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024 / 1024


def now() -> str:
    return datetime.now().strftime("%Y-%m-%d %H:%M:%S")


@contextlib.contextmanager
def timed(name: str, state: dict, summary: list):
    state["stage"] = name
    start = time.perf_counter()
    logging.info("STAGE_START name=%s rss_gb=%.3f", name, max_rss_gb())
    try:
        yield
    except Exception:
        elapsed = time.perf_counter() - start
        logging.exception(
            "STAGE_FAIL name=%s elapsed_sec=%.3f rss_gb=%.3f",
            name,
            elapsed,
            max_rss_gb(),
        )
        summary.append((name, elapsed, "FAIL"))
        raise
    else:
        elapsed = time.perf_counter() - start
        logging.info(
            "STAGE_END name=%s elapsed_sec=%.3f rss_gb=%.3f",
            name,
            elapsed,
            max_rss_gb(),
        )
        summary.append((name, elapsed, "OK"))


def start_heartbeat(state: dict, stop_event: threading.Event, interval_sec: int = 300):
    main_ident = threading.main_thread().ident

    def loop():
        while not stop_event.wait(interval_sec):
            frame = sys._current_frames().get(main_ident)
            stack = "".join(traceback.format_stack(frame, limit=12)) if frame else ""
            logging.info(
                "HEARTBEAT stage=%s elapsed_sec=%.1f rss_gb=%.3f\nMAIN_STACK:\n%s",
                state.get("stage"),
                time.perf_counter() - state["run_start"],
                max_rss_gb(),
                stack.rstrip(),
            )

    thread = threading.Thread(target=loop, name="timing-heartbeat", daemon=True)
    thread.start()
    return thread


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--smi-dir",
        type=Path,
        default=Path(__file__).resolve().parent,
        help="Directory containing the SMI h5ad files.",
    )
    parser.add_argument(
        "--heartbeat-sec",
        type=int,
        default=300,
        help="Interval for stack/RSS heartbeat logging.",
    )
    args = parser.parse_args()

    smi_dir = args.smi_dir.resolve()
    run_id = datetime.now().strftime("%Y%m%d_%H%M%S")
    out_dir = smi_dir / "timed_runs" / run_id
    out_dir.mkdir(parents=True, exist_ok=True)
    log_path = out_dir / "cosmx_smi_sp_svc_timed.log"

    log_file = log_path.open("a", buffering=1)
    sys.stdout = Tee(sys.__stdout__, log_file)
    sys.stderr = Tee(sys.__stderr__, log_file)
    logging.basicConfig(
        level=logging.INFO,
        format="[%(asctime)s] [%(levelname)s] %(message)s",
        handlers=[logging.StreamHandler(sys.stdout)],
        force=True,
    )
    faulthandler.enable(file=log_file)

    state = {"stage": "startup", "run_start": time.perf_counter()}
    stop_event = threading.Event()
    start_heartbeat(state, stop_event, args.heartbeat_sec)
    summary = []
    total_start = time.perf_counter()

    logging.info("RUN_START time=%s smi_dir=%s out_dir=%s", now(), smi_dir, out_dir)
    logging.info("python=%s", sys.version.replace("\n", " "))
    logging.info("cwd_before=%s", os.getcwd())
    os.chdir(smi_dir)
    logging.info("cwd_after=%s", os.getcwd())

    try:
        with timed("cell0_imports", state, summary):
            import matplotlib

            matplotlib.use("Agg")
            import numpy as np
            import pandas as pd
            import scanpy as sc
            from revise.backend.runners.sp_svc_application import SpSVC
            from revise.config.runner_conf import ApplicationSpConf
            from revise.utils.logging import Logger

            logging.info("scanpy=%s", sc.__version__)

        my36colors = [
            "#E5D2DD", "#53A85F", "#F1BB72", "#F3B1A0", "#D6E7A3", "#57C3F3",
            "#476D87", "#E95C59", "#E59CC4", "#AB3282", "#23452F", "#BD956A",
            "#8C549C", "#585658", "#9FA3A8", "#E0D4CA", "#5F3D69", "#C5DEBA",
            "#58A4C3", "#E4C755", "#F7F398", "#AA9A59", "#E63863", "#E39A35",
            "#C1E6F3", "#6778AE", "#91D0BE", "#B53E2B", "#712820", "#DCC1DD",
            "#CCE0F5", "#CCC9E6", "#625D9E", "#68A180", "#3A6963", "#968175",
        ]
        cols = [
            "#ED6355", "#41A98E", "#00B4D8", "#EFA63A", "#AB3282", "#AA9A59",
            "#625D9E", "#0073C2FF", "#868686FF", "#003C67FF", "#8F7700FF",
            "#3B3B3BFF", "pink", "black",
        ]

        required_inputs = [
            smi_dir / "sc_downsampled_deconvST_REVISE.h5ad",
            smi_dir / "CosMx-SMI-MajorType-Annotated.h5ad",
        ]
        optional_late_inputs = [
            smi_dir / "biomart_mart_export.txt",
            smi_dir / "genes_black_pythyon.txt",
        ]
        for path in required_inputs:
            logging.info("INPUT_REQUIRED path=%s exists=%s", path, path.exists())
            if not path.exists():
                raise FileNotFoundError(path)
        for path in optional_late_inputs:
            logging.warning("INPUT_LATE path=%s exists=%s", path, path.exists())

        with timed("cell4_read_sc_ref_h5ad", state, summary):
            adata_sc_ref = sc.read_h5ad(smi_dir / "sc_downsampled_deconvST_REVISE.h5ad")
            print("X shape:", adata_sc_ref.X.shape)
            print("X max:", adata_sc_ref.X.max())

        with timed("cell5_6_prepare_sc_ref_labels", state, summary):
            print(adata_sc_ref.obs["Major.type"].value_counts())
            adata_sc_ref.obs["Major.type"] = adata_sc_ref.obs["Major.type"].replace(
                "Epi", "Epithelial"
            )
            adata_sc_ref.obs["Level1"] = adata_sc_ref.obs["Major.type"]
            print(adata_sc_ref.obs["Level1"].value_counts())

        with timed("cell7_read_st_h5ad", state, summary):
            adata_st = sc.read_h5ad(smi_dir / "CosMx-SMI-MajorType-Annotated.h5ad")
            print("X shape:", adata_st.X.shape)
            print("X max:", adata_st.X.max())

        with timed("cell8_11_prepare_st_labels", state, summary):
            adata_st.obs["Level1"] = adata_st.obs["Major.type"]
            print(adata_st.obs["Level1"].value_counts())
            adata_st = adata_st[adata_st.obs["Level1"] != "Undefined"].copy()
            adata_st.obs["Level1"] = adata_st.obs["Level1"].cat.remove_unused_categories()
            print(adata_st.obs["Level1"].value_counts())
            print(adata_st.obs.head(2).to_string())

        with timed("cell12_set_spatial_and_init_sp_svc", state, summary):
            if "spatial" not in adata_st.obsm.keys():
                adata_st.obsm["spatial"] = np.vstack(
                    [adata_st.obs["x_slide_mm"], adata_st.obs["y_slide_mm"]]
                ).T
            logger = Logger().get_logger()
            sp_config = ApplicationSpConf(
                sample_name="CosMx_spSVC",
                raw_data_path=str(smi_dir) + "/",
                result_root_path=str(out_dir / "SMI-REVISE-spSVC") + "/",
                st_file="dummy_st.h5ad",
                sc_ref_file="dummy_sc.h5ad",
                annotate_mode="pot",
                cell_type_col="Level1",
                confidence_col="dummy_confidence",
                unknown_key="dummy_unknown",
                rec_graph_method="joint",
                rec_graph_alpha=0.4,
                rec_graph_n_neighbors=10,
                plot_flag=False,
            )
            print("Initializing sp-SVC model...")
            sp_imputer = SpSVC(
                st_adata=adata_st,
                sc_ref_adata=adata_sc_ref,
                config=sp_config,
                logger=logger,
            )

        with timed("cell12_local_refinement", state, summary):
            print("Starting local graph-convolution refinement...")
            sp_imputer.local_refinement()
            adata_st_smoothed = sp_imputer.svc["sp_svc"].copy()
            print(f"Smoothed matrix shape: {adata_st_smoothed.shape}")

        with timed("cell13_write_smoothed_h5ad", state, summary):
            adata_st_smoothed.write(out_dir / "CosMx-SMI-adata_st_smoothed.h5ad")

        with timed("cell15_normalize_log1p", state, summary):
            sc.pp.normalize_total(adata_st_smoothed, target_sum=1e4)
            sc.pp.log1p(adata_st_smoothed)

        with timed("cell16_highly_variable_genes", state, summary):
            sc.pp.highly_variable_genes(adata_st_smoothed, n_top_genes=2000)

        with timed("cell17_filter_hvgs_by_gene_lists", state, summary):
            gene_info = pd.read_csv(smi_dir / "biomart_mart_export.txt", sep="\t")
            coding_genes_info = gene_info[
                ~gene_info["GeneType"].isin(["lncRNA", "processed_pseudogene"])
            ]
            coding_genes_to_keep = set(coding_genes_info["gene"].dropna()).union(
                set(coding_genes_info["GeneSynonym"].dropna())
            )
            genes_black_df = pd.read_csv(smi_dir / "genes_black_pythyon.txt", header=None)
            genes_black_to_remove = set(genes_black_df[0])
            mito_genes_to_remove = set(
                adata_st_smoothed.var_names[
                    adata_st_smoothed.var_names.str.startswith("MT-")
                ]
            )
            print(f"Number of coding genes to keep: {len(coding_genes_to_keep)}")
            print(f"Number of blacklist genes to remove: {len(genes_black_to_remove)}")
            print(f"Number of mitochondrial genes to remove: {len(mito_genes_to_remove)}")
            current_hvgs = set(
                adata_st_smoothed.var_names[adata_st_smoothed.var["highly_variable"]]
            )
            final_hvgs = current_hvgs.intersection(coding_genes_to_keep)
            final_hvgs = final_hvgs.difference(genes_black_to_remove)
            final_hvgs = final_hvgs.difference(mito_genes_to_remove)
            print(f"Number of hvgs to retain {len(final_hvgs)}")

        with timed("cell18_19_scale_hvgs", state, summary):
            adata_st_smoothed.raw = adata_st_smoothed.copy()
            adata_st_smoothed.var["highly_variable"] = adata_st_smoothed.var_names.isin(
                final_hvgs
            )
            adata_st_smoothed = adata_st_smoothed[
                :, adata_st_smoothed.var.highly_variable
            ]
            sc.pp.scale(adata_st_smoothed, max_value=10)

        with timed("cell20_pca", state, summary):
            sc.tl.pca(adata_st_smoothed, svd_solver="arpack")

        with timed("cell21_neighbors", state, summary):
            sc.pp.neighbors(adata_st_smoothed, n_neighbors=10, n_pcs=40)

        with timed("cell22_leiden", state, summary):
            resolutions = [0.5, 1, 1.5]
            for res in resolutions:
                sc.tl.leiden(
                    adata_st_smoothed,
                    resolution=res,
                    flavor="igraph",
                    key_added=f"leiden_cluster_res.{res}",
                )

        with timed("cell23_umap", state, summary):
            sc.tl.umap(adata_st_smoothed)

        with timed("cell24_plot_umap", state, summary):
            resolutions = [0.5, 1, 1.5]
            fig = sc.pl.umap(
                adata_st_smoothed,
                color=[f"leiden_cluster_res.{r}" for r in resolutions],
                ncols=3,
                frameon=False,
                legend_loc="on data",
                title=[f"res={r}" for r in resolutions],
                show=False,
                palette=my36colors + cols,
                size=1,
                return_fig=True,
            )
            fig.savefig(out_dir / "umap_leiden_resolutions.png", dpi=200, bbox_inches="tight")

    finally:
        stop_event.set()
        total_elapsed = time.perf_counter() - total_start
        logging.info("RUN_SUMMARY_START")
        for name, elapsed, status in summary:
            logging.info(
                "SUMMARY_STAGE name=%s elapsed_sec=%.3f elapsed_min=%.3f status=%s",
                name,
                elapsed,
                elapsed / 60,
                status,
            )
        logging.info(
            "RUN_END total_elapsed_sec=%.3f total_elapsed_hr=%.3f rss_gb=%.3f log=%s",
            total_elapsed,
            total_elapsed / 3600,
            max_rss_gb(),
            log_path,
        )
        log_file.close()

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
