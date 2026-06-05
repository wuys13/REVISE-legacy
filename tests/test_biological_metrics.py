import subprocess
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import pytest
from scipy import sparse

from revise.analysis.biological_metrics import compute_asw
from revise.analysis.biological_metrics import compute_conditional_moran_i
from revise.analysis.biological_metrics import compute_identity_metrics
from revise.analysis.biological_metrics import compute_local_label_entropy
from revise.analysis.biological_metrics import compute_tmp_mer
from revise.analysis.biological_metrics import make_cell_type_mean_baseline
from revise.analysis.biological_metrics import shannon_entropy_from_labels
from revise.analysis.biological_metrics import summarize_conditional_moran_i


REPO_ROOT = Path(__file__).resolve().parents[1]


def _adata_with_connectivity():
    x = np.array(
        [
            [1.0, 0.0],
            [1.0, 0.0],
            [0.0, 1.0],
            [0.0, 1.0],
        ]
    )
    obs = pd.DataFrame(
        {
            "Level1": ["A", "A", "B", "B"],
            "pred_label": ["A", "A", "B", "B"],
        },
        index=[f"c{i}" for i in range(4)],
    )
    var = pd.DataFrame(index=["g_same", "g_diff"])
    adata = ad.AnnData(X=x, obs=obs, var=var)
    rows = np.array([0, 1, 2, 3, 1, 2])
    cols = np.array([1, 0, 3, 2, 2, 1])
    data = np.ones(rows.shape[0])
    adata.obsp["spatial_connectivities"] = sparse.csr_matrix((data, (rows, cols)), shape=(4, 4))
    adata.obsm["X_pca"] = np.array([[0.0, 0.0], [0.1, 0.0], [4.0, 4.0], [4.1, 4.0]])
    return adata


def test_compute_conditional_moran_i_separates_same_and_cross_type_edges():
    adata = _adata_with_connectivity()

    result = compute_conditional_moran_i(
        adata,
        cell_type_col="Level1",
        normalize=False,
        log1p=False,
    )

    first = result.loc[result["Gene"] == "g_same"].iloc[0]
    assert first["MISC"] == pytest.approx(1.0)
    assert first["MIDC"] == pytest.approx(-1.0)
    assert int(first["n_same_edges"]) == 4
    assert int(first["n_diff_edges"]) == 2

    summary = summarize_conditional_moran_i(result)
    assert set(["MISC_mean", "MIDC_mean", "MISC_median", "MIDC_median"]).issubset(summary.columns)


def test_compute_tmp_mer_matches_marker_formula_and_macro_average():
    x = np.array(
        [
            [10.0, 2.0, 1.0, 0.0],
            [10.0, 2.0, 1.0, 0.0],
            [1.0, 0.0, 8.0, 4.0],
            [1.0, 0.0, 8.0, 4.0],
        ]
    )
    obs = pd.DataFrame({"Level1": ["T", "T", "B", "B"]})
    var = pd.DataFrame(index=["CD3D", "CD3E", "MS4A1", "CD79A"])
    adata = ad.AnnData(X=x, obs=obs, var=var)

    per_target, macro = compute_tmp_mer(
        adata,
        label_col="Level1",
        marker_map={"T": ["CD3D", "CD3E"], "B": ["MS4A1", "CD79A"]},
    )

    t_row = per_target.loc[per_target["target_cell_type"] == "T"].iloc[0]
    assert t_row["TMP"] == pytest.approx(24.0 / (24.0 + 2.0 + 1e-8))
    assert t_row["MER"] == pytest.approx(6.0 / (0.5 + 1e-8))
    assert int(macro.loc[0, "n_targets_ok"]) == 2
    assert macro.loc[0, "TMP_macro"] > 0.8


def test_local_label_entropy_and_global_entropy_detect_mixed_neighborhoods():
    adata = _adata_with_connectivity()

    per_cell, summary = compute_local_label_entropy(adata, label_col="Level1", include_self=False)

    c0 = per_cell.loc[per_cell["obs_name"] == "c0"].iloc[0]
    c1 = per_cell.loc[per_cell["obs_name"] == "c1"].iloc[0]
    assert c0["local_label_entropy"] == pytest.approx(0.0)
    assert c1["local_label_entropy"] == pytest.approx(1.0)
    assert summary.loc[0, "local_label_entropy_mean"] > 0
    assert shannon_entropy_from_labels(["A", "A", "B", "B"], normalize=True) == pytest.approx(1.0)


def test_compute_asw_uses_embedding_and_cell_type_mean_baseline_preserves_layout():
    adata = _adata_with_connectivity()

    asw = compute_asw(adata, label_col="Level1", embedding_key="X_pca")
    assert np.isfinite(asw)

    identity = compute_identity_metrics(
        adata,
        label_col="Level1",
        embedding_key="X_pca",
        true_label_col="Level1",
        pred_label_col="pred_label",
    )
    assert set(identity["metric"]) == {"ASW", "ARI", "NMI"}
    assert identity.loc[identity["metric"] == "ARI", "value"].iloc[0] == pytest.approx(1.0)
    assert identity.loc[identity["metric"] == "NMI", "value"].iloc[0] == pytest.approx(1.0)

    baseline = make_cell_type_mean_baseline(adata, label_col="Level1")
    assert baseline.obs_names.tolist() == adata.obs_names.tolist()
    assert baseline.var_names.tolist() == adata.var_names.tolist()
    np.testing.assert_allclose(baseline.X[0], [1.0, 0.0])
    np.testing.assert_allclose(baseline.X[2], [0.0, 1.0])
    assert baseline.uns["cell_type_mean_baseline"]["label_col"] == "Level1"


def test_compute_biological_metrics_cli_writes_expected_csvs(tmp_path):
    adata = _adata_with_connectivity()
    h5ad = tmp_path / "input.h5ad"
    marker_yaml = tmp_path / "markers.yaml"
    output = tmp_path / "metrics"
    adata.write_h5ad(h5ad)
    marker_yaml.write_text(
        "selected_marker_genes:\n"
        "  A: [g_same]\n"
        "  B: [g_diff]\n",
        encoding="utf-8",
    )

    subprocess.run(
        [
            sys.executable,
            "scripts/compute_biological_metrics.py",
            "--input-h5ad",
            str(h5ad),
            "--output-dir",
            str(output),
            "--label-col",
            "Level1",
            "--true-label-col",
            "Level1",
            "--pred-label-col",
            "pred_label",
            "--marker-yaml",
            str(marker_yaml),
            "--no-normalize",
        ],
        cwd=REPO_ROOT,
        check=True,
    )

    expected = {
        "conditional_moran.csv",
        "conditional_moran_summary.csv",
        "local_label_entropy.csv",
        "local_label_entropy_summary.csv",
        "identity_metrics.csv",
        "tmp_mer.csv",
        "tmp_mer_macro.csv",
    }
    assert expected.issubset({path.name for path in output.iterdir()})
    identity = pd.read_csv(output / "identity_metrics.csv")
    assert set(identity["metric"]) == {"ASW", "ARI", "NMI"}
