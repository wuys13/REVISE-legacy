from types import SimpleNamespace

import numpy as np
import pandas as pd
from anndata import AnnData
from scipy import sparse

import benchmark_identity_free_ablation as ablation


class _Logger:
    def info(self, *args, **kwargs):
        pass

    def warning(self, *args, **kwargs):
        pass


def test_identity_free_sp_reconstructs_all_cells_without_using_seg_error(monkeypatch):
    n_obs = 60
    n_vars = 5
    obs_names = [f"cell_{i}" for i in range(n_obs)]
    var_names = [f"gene_{i}" for i in range(n_vars)]
    X = sparse.csr_matrix(np.arange(n_obs * n_vars, dtype=float).reshape(n_obs, n_vars) + 1.0)
    obs = pd.DataFrame(
        {
            "Level1": [ablation.IDENTITY_FREE_LABEL] * n_obs,
            "seg_error": ["Unchanged"] * 30 + ["Diminishing"] * 30,
        },
        index=obs_names,
    )
    adata = AnnData(X=X, obs=obs, var=pd.DataFrame(index=var_names))
    adata.obsm["spatial"] = np.column_stack([np.arange(n_obs), np.zeros(n_obs)])

    config = SimpleNamespace(
        cell_type_col="Level1",
        rec_graph_method="joint",
        rec_graph_alpha=0.8,
        rec_graph_exp_neighbor_num=3,
        rec_graph_spatial_neighbor_num=3,
        rec_graph_n_neighbors=3,
        rec_pot_reg=1.0,
        rec_pot_reg_m=0.0,
        rec_pot_reg_type="kl",
        rec_alpha=1.0,
    )
    runner = SimpleNamespace(st_adata=adata, config=config, logger=_Logger(), svc={})
    calls = {}

    def fake_get_adjacency_graph(adata_ordered, **kwargs):
        calls["graph_n_obs"] = adata_ordered.n_obs
        graph = sparse.lil_matrix((adata_ordered.n_obs, adata_ordered.n_obs), dtype=float)
        for row in range(n_obs):
            graph[row, n_obs : 2 * n_obs] = 1.0
        return graph.tocsr()

    def fake_sinkhorn_unbalanced(nu, mu, cost, **kwargs):
        calls["cost_shape"] = cost.shape
        return np.ones_like(cost)

    monkeypatch.setattr(ablation, "get_adjacency_graph", fake_get_adjacency_graph)
    monkeypatch.setattr(ablation.ot.unbalanced, "sinkhorn_unbalanced", fake_sinkhorn_unbalanced)

    ablation._run_identity_free_sp(runner)

    assert int(runner.st_adata.obs["no_effect"].sum()) == 0
    assert calls["graph_n_obs"] == n_obs
    assert calls["cost_shape"] == (config.rec_graph_n_neighbors, n_obs)
    assert runner.svc["sp_svc"].n_obs == n_obs
    assert set(runner.svc["sp_svc"].obs_names) == set(obs_names)


def test_identity_free_impute_subclusters_use_main_all_panel_graph_leiden(monkeypatch):
    n_obs = 6
    n_vars = 4
    obs_names = [f"cell_{i}" for i in range(n_obs)]
    var_names = [f"gene_{i}" for i in range(n_vars)]
    X = sparse.csr_matrix(np.arange(n_obs * n_vars, dtype=float).reshape(n_obs, n_vars) + 1.0)
    obs = pd.DataFrame(
        {"Level1": [ablation.IDENTITY_FREE_LABEL] * n_obs},
        index=obs_names,
    )
    adata = AnnData(X=X, obs=obs, var=pd.DataFrame(index=var_names))
    conf = SimpleNamespace(cell_type_col="Level1", rec_subcluster_resolution=3)
    calls = {}

    def fake_get_adjacency_graph(adata_ordered, **kwargs):
        calls["graph_kwargs"] = kwargs
        calls["graph_n_obs"] = adata_ordered.n_obs
        return sparse.eye(adata_ordered.n_obs, format="csr")

    def fake_leiden(adata_ordered, adjacency, resolution, key_added):
        calls["leiden_resolution"] = resolution
        calls["leiden_key"] = key_added
        calls["adjacency_shape"] = adjacency.shape
        adata_ordered.obs[key_added] = ["0", "0", "1", "1", "2", "2"]

    monkeypatch.setattr(ablation, "get_adjacency_graph", fake_get_adjacency_graph)
    monkeypatch.setattr(ablation.sc.tl, "leiden", fake_leiden)

    out, subcluster_key = ablation._build_identity_free_all_panel_subclusters(adata, conf, logger=_Logger())

    assert subcluster_key == "leiden_3"
    assert calls["graph_n_obs"] == n_obs
    assert calls["graph_kwargs"] == {
        "data_type": "sc",
        "neighbors_method": "pca",
        "alpha": 0,
    }
    assert calls["leiden_resolution"] == 3
    assert calls["leiden_key"] == "leiden_3"
    assert calls["adjacency_shape"] == (n_obs, n_obs)
    assert out.n_obs == n_obs
    assert set(out.obs["Level1"]) == {ablation.IDENTITY_FREE_LABEL}
    assert set(out.obs[subcluster_key]) == {"__all___0", "__all___1", "__all___2"}


def test_main_graph_compatibility_patch_is_scoped(monkeypatch):
    calls = {}

    def fake_neighbors(*args, **kwargs):
        calls["transformer"] = kwargs.get("transformer")

    monkeypatch.setattr(ablation.sc.pp, "neighbors", fake_neighbors)
    original_sparse_stats = ablation.scanpy_preprocess_utils.sparse_mean_variance_axis
    X = sparse.csr_matrix(np.array([[1.0, 0.0, 2.0], [3.0, 4.0, 0.0]], dtype=np.float32))

    with ablation._main_graph_compatibility_patches():
        mean, variance = ablation.scanpy_preprocess_utils.sparse_mean_variance_axis(X, axis=0)
        ablation.sc.pp.neighbors(object(), n_neighbors=3)

    expected = X.toarray()
    assert np.allclose(mean, expected.mean(axis=0))
    assert np.allclose(variance, expected.var(axis=0))
    assert calls["transformer"] == "sklearn"
    assert ablation.scanpy_preprocess_utils.sparse_mean_variance_axis is original_sparse_stats
    assert ablation.sc.pp.neighbors is fake_neighbors
