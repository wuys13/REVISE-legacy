import logging

import numpy as np
import pytest
from anndata import AnnData

from revise.utils.sst_input import ensure_all_cells_in_spot


def _spot_adata(counts, spot_names=None):
    spot_names = spot_names or [f"spot_{i}" for i in range(len(counts))]
    adata = AnnData(np.asarray(counts, dtype=float)[:, None])
    adata.obs_names = spot_names
    adata.var_names = ["GeneA"]
    adata.obsm["spatial"] = np.column_stack(
        [np.arange(len(counts), dtype=float), np.zeros(len(counts))]
    )
    return adata


def test_existing_all_cells_in_spot_is_validated_and_preserved():
    adata = _spot_adata([10, 20], ["spot_a", "spot_b"])
    adata.uns["all_cells_in_spot"] = {
        "spot_a": np.asarray(["cell_a", "cell_b"]),
        "spot_b": ["cell_c"],
        "extra_spot": ["ignored_extra_cell"],
    }

    ensure_all_cells_in_spot(adata)

    assert adata.uns["all_cells_in_spot"]["spot_a"] == ["cell_a", "cell_b"]
    assert adata.uns["all_cells_in_spot"]["spot_b"] == ["cell_c"]
    assert adata.obs["estimated_cell_count"].tolist() == [2, 1]


def test_existing_all_cells_in_spot_rejects_string_values():
    adata = _spot_adata([10], ["spot_a"])
    adata.uns["all_cells_in_spot"] = {"spot_a": "cell_a"}

    with pytest.raises(TypeError, match="not a string"):
        ensure_all_cells_in_spot(adata)


def test_missing_all_cells_in_spot_uses_transcript_count_fallback(caplog):
    adata = _spot_adata([10, 20, 40], ["s1", "s2", "s3"])
    logger = logging.getLogger("test_missing_all_cells_in_spot_uses_transcript_count_fallback")

    with caplog.at_level(logging.WARNING):
        ensure_all_cells_in_spot(adata, logger=logger)

    assert adata.obs["transcript_counts"].tolist() == [10.0, 20.0, 40.0]
    assert adata.obs["estimated_cell_count"].tolist() == [2, 4, 8]
    assert adata.uns["all_cells_in_spot"] == {
        "s1": ["s1_vc_00", "s1_vc_01"],
        "s2": ["s2_vc_00", "s2_vc_01", "s2_vc_02", "s2_vc_03"],
        "s3": [
            "s3_vc_00",
            "s3_vc_01",
            "s3_vc_02",
            "s3_vc_03",
            "s3_vc_04",
            "s3_vc_05",
            "s3_vc_06",
            "s3_vc_07",
        ],
    }
    assert "generated default virtual-cell ids" in caplog.text


def test_missing_all_cells_in_spot_benchmark_uses_nearest_gt_cell_ids(caplog):
    st_adata = _spot_adata([10, 10], ["left", "right"])
    st_adata.obsm["spatial"] = np.asarray([[0.0, 0.0], [10.0, 0.0]])

    real_adata = AnnData(np.ones((3, 1)))
    real_adata.obs_names = ["cell_left", "cell_right", "cell_far"]
    real_adata.var_names = ["GeneA"]
    real_adata.obsm["spatial"] = np.asarray([[1.0, 0.0], [9.0, 0.0], [25.0, 0.0]])
    logger = logging.getLogger("test_missing_all_cells_in_spot_benchmark_uses_nearest_gt_cell_ids")

    with caplog.at_level(logging.WARNING):
        ensure_all_cells_in_spot(st_adata, logger=logger, real_adata=real_adata)

    assert st_adata.uns["all_cells_in_spot"] == {
        "left": ["cell_left"],
        "right": ["cell_right"],
    }
    assert st_adata.obs["estimated_cell_count"].tolist() == [1, 1]
    assert "inferred benchmark spot-cell mapping" in caplog.text
