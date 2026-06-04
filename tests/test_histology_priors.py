import numpy as np
from anndata import AnnData, read_h5ad
from skimage import io

from revise.preprocess.histology_priors import (
    HISTOLOGY_PRIOR_KEY,
    build_histology_prior_h5ad,
    build_spot_cell_mapping,
    extract_labeled_mask_cells,
    load_spot_table,
)
from revise.utils.sst_input import ALL_CELLS_IN_SPOT_KEY


def _synthetic_histology_inputs():
    image = np.zeros((12, 12, 3), dtype=np.uint8)
    image[..., 0] = 20
    image[..., 1] = 40
    image[..., 2] = 60
    image[1:4, 1:4] = [120, 80, 40]
    image[7:10, 7:10] = [40, 120, 80]

    mask = np.zeros((12, 12), dtype=np.uint16)
    mask[1:4, 1:4] = 1
    mask[7:10, 7:10] = 2
    return image, mask


def _spot_adata():
    adata = AnnData(np.asarray([[10.0], [20.0], [30.0]]))
    adata.obs_names = ["spot_a", "spot_b", "spot_c"]
    adata.var_names = ["GeneA"]
    adata.obsm["spatial"] = np.asarray(
        [
            [2.0, 2.0],
            [8.0, 8.0],
            [30.0, 30.0],
        ]
    )
    return adata


def test_extract_labeled_mask_cells_uses_image_intensity():
    image, mask = _synthetic_histology_inputs()

    cells = extract_labeled_mask_cells(mask, image=image, cell_id_prefix="cell")

    assert cells["cell_id"].tolist() == ["cell_1", "cell_2"]
    assert cells.loc[0, "x"] == 2.0
    assert cells.loc[0, "y"] == 2.0
    assert cells["area"].tolist() == [9.0, 9.0]
    assert "mean_intensity" in cells.columns
    assert cells["mean_intensity"].notna().all()


def test_build_spot_cell_mapping_assigns_cells_to_nearest_spots():
    image, mask = _synthetic_histology_inputs()
    cells = extract_labeled_mask_cells(mask, image=image, cell_id_prefix="cell")
    spots = _spot_adata().to_df()
    spots = spots.assign(
        spot_id=["spot_a", "spot_b", "spot_c"],
        x=[2.0, 8.0, 30.0],
        y=[2.0, 8.0, 30.0],
    )[["spot_id", "x", "y"]]

    mapping = build_spot_cell_mapping(cells, spots, spot_radius=5.0)

    assert mapping == {
        "spot_a": ["cell_1"],
        "spot_b": ["cell_2"],
        "spot_c": [],
    }


def test_build_histology_prior_h5ad_writes_mapping_and_provenance(tmp_path):
    image, mask = _synthetic_histology_inputs()
    st_path = tmp_path / "st.h5ad"
    image_path = tmp_path / "histology.png"
    mask_path = tmp_path / "mask.tif"
    out_path = tmp_path / "st_with_histology_prior.h5ad"

    _spot_adata().write_h5ad(st_path)
    io.imsave(image_path, image, check_contrast=False)
    io.imsave(mask_path, mask, check_contrast=False)

    result = build_histology_prior_h5ad(
        st_h5ad_path=st_path,
        image_path=image_path,
        mask_path=mask_path,
        out_h5ad_path=out_path,
        spot_radius=5.0,
        cell_id_prefix="cell",
    )
    saved = read_h5ad(out_path)
    saved_mapping = {
        spot_id: list(cells)
        for spot_id, cells in saved.uns[ALL_CELLS_IN_SPOT_KEY].items()
    }

    assert result.mapping["spot_a"] == ["cell_1"]
    assert saved_mapping["spot_a"] == ["cell_1"]
    assert saved_mapping["spot_b"] == ["cell_2"]
    assert saved_mapping["spot_c"][0] == "spot_c_vc_00"
    assert saved.obs["estimated_cell_count"].tolist() == [1, 1, 6]
    assert saved.uns[HISTOLOGY_PRIOR_KEY]["n_image_mapped_spots"] == 2
    assert saved.uns[HISTOLOGY_PRIOR_KEY]["n_fallback_spots"] == 1
    assert list(saved.uns[HISTOLOGY_PRIOR_KEY]["image_summary"]["shape"]) == [12, 12, 3]


def test_load_spot_table_accepts_visium_fullres_columns(tmp_path):
    spots_path = tmp_path / "spots.csv"
    spots_path.write_text(
        "barcode,pxl_col_in_fullres,pxl_row_in_fullres\n"
        "spot_a,2,3\n"
        "spot_b,8,9\n",
        encoding="utf-8",
    )

    spots = load_spot_table(spots_path)

    assert spots.to_dict(orient="list") == {
        "spot_id": ["spot_a", "spot_b"],
        "x": [2, 8],
        "y": [3, 9],
    }
