import sys
import types

import numpy as np
import pytest
from anndata import AnnData, read_h5ad

from revise.io import REVISEInputService
from revise.io.spatialdata_service import SpatialDataInputError


def _adata():
    adata = AnnData(np.asarray([[1.0, 2.0], [3.0, 4.0]]))
    adata.obs_names = ["cell_a", "cell_b"]
    adata.var_names = ["GeneA", "GeneB"]
    adata.obs["x"] = [10.0, 20.0]
    adata.obs["y"] = [1.5, 2.5]
    adata.obsm["spatial"] = np.asarray([[10.0, 1.5], [20.0, 2.5]])
    return adata


def _assert_same_adata(left, right):
    np.testing.assert_array_equal(np.asarray(left.X), np.asarray(right.X))
    assert left.obs_names.tolist() == right.obs_names.tolist()
    assert left.var_names.tolist() == right.var_names.tolist()
    assert left.obs.equals(right.obs)
    assert set(left.obsm.keys()) == set(right.obsm.keys())
    for key in left.obsm.keys():
        np.testing.assert_array_equal(np.asarray(left.obsm[key]), np.asarray(right.obsm[key]))


def test_default_h5ad_read_matches_scanpy_read_h5ad(tmp_path):
    path = tmp_path / "input.h5ad"
    _adata().write_h5ad(path)

    direct = read_h5ad(path)
    service = REVISEInputService(io_config={}).read_st_adata(path)

    _assert_same_adata(service, direct)


def test_load_bundle_keeps_h5ad_roles_separate(tmp_path):
    st_path = tmp_path / "st.h5ad"
    sc_path = tmp_path / "sc.h5ad"
    gt_path = tmp_path / "gt.h5ad"
    _adata().write_h5ad(st_path)
    _adata().write_h5ad(sc_path)
    _adata().write_h5ad(gt_path)

    bundle = REVISEInputService(io_config={"input_format": "h5ad"}).load_bundle(
        st_path=st_path,
        sc_ref_path=sc_path,
        real_st_path=gt_path,
    )

    _assert_same_adata(bundle.st_adata, read_h5ad(st_path))
    _assert_same_adata(bundle.sc_ref_adata, read_h5ad(sc_path))
    _assert_same_adata(bundle.real_st_adata, read_h5ad(gt_path))
    assert bundle.sdata is None
    assert bundle.source_report["st"]["format"] == "h5ad"


def test_spatialdata_zarr_table_uses_obs_coordinates(monkeypatch, tmp_path):
    table = _adata()
    del table.obsm["spatial"]

    class FakeSpatialData:
        def __init__(self):
            self.tables = {"table": table}

    fake_module = types.ModuleType("spatialdata")
    fake_sdata = FakeSpatialData()
    fake_module.read_zarr = lambda path: fake_sdata
    monkeypatch.setitem(sys.modules, "spatialdata", fake_module)

    service = REVISEInputService(
        io_config={
            "input_format": "spatialdata",
            "spatialdata_path": str(tmp_path / "sample.zarr"),
        }
    )

    loaded = service.read_st_adata(tmp_path / "ignored.h5ad")

    assert loaded is not table
    np.testing.assert_array_equal(loaded.obsm["spatial"], np.asarray([[10.0, 1.5], [20.0, 2.5]]))
    assert loaded.uns["revise_input"]["spatialdata"]["table_key"] == "table"


def test_spatialdata_multiple_tables_require_explicit_selection(monkeypatch, tmp_path):
    class FakeSpatialData:
        def __init__(self):
            self.tables = {"a": _adata(), "b": _adata()}

    fake_module = types.ModuleType("spatialdata")
    fake_module.read_zarr = lambda path: FakeSpatialData()
    monkeypatch.setitem(sys.modules, "spatialdata", fake_module)

    service = REVISEInputService(
        io_config={
            "input_format": "spatialdata",
            "spatialdata_path": str(tmp_path / "sample.zarr"),
        }
    )

    with pytest.raises(SpatialDataInputError, match="multiple tables"):
        service.read_st_adata(tmp_path / "ignored.h5ad")
