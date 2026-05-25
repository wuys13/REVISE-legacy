import numpy as np
import ot
import scanpy as sc

from revise.backend.runners.benchmark_svc import BenchmarkSVC
from revise.backend.kernels import GraphAggregateKernel as GraphAggregate
from revise.backend.kernels import SpotSrKernel as SpotSr
from revise.backend.ops.meta import construct_sc_ref
from revise.backend.ops.meta import get_sc_obs
from revise.backend.ops.meta import get_true_cell_type
from revise.backend.ops.posterior_conditioning import (
    posterior_conditioning_mode,
    posterior_reference_allocation,
)
from revise.backend.ops.topology import get_adjacency_graph


class ScSVCSr(BenchmarkSVC):
    """
    sc-SVC super-resolution for benchmark CFs: spot size/ batch effect.
    
    This class reconstructs single-cell resolution expression profiles
    from spatial transcriptomics data by redistributing spot-level
    expressions to virtual cells using cell type contributions.
    """
    def __init__(self, st_adata, sc_ref_adata, config, real_st_adata, logger):
        super().__init__(st_adata, sc_ref_adata, config, real_st_adata, logger)
        self._adata_validate()
        self._adata_validate_dec()
        self._adata_processing()
        self.svc_obs = self._get_svc_obs()
        self.spot_sr = SpotSr(self.config, self.logger)
        self.graph_aggregate = GraphAggregate(self.config, self.logger)
        self.svc = {}

    def _adata_validate_dec(self):

        assert "all_cells_in_spot" in self.st_adata.uns, "spot-sc mapping is not in st_adata.uns"

    def _get_svc_obs(self):
        svc_obs = get_sc_obs(self.st_adata.obs.index, self.st_adata.uns['all_cells_in_spot'], self.st_adata.obsm["spatial"])
        svc_obs = get_true_cell_type(svc_obs, self.real_st_adata)
        return svc_obs

    def local_refinement(self, *args, **kwargs):
        """Reconstruct single-cell expression profiles from spot-level data.

        1. Assigns cell types to each virtual cell using SpotSr
        2. Constructs cell type reference profiles
        3. Calculates gene expression for each cell based on spot contributions
        4. Normalizes expressions to 10,000 counts per cell
        
        The reconstructed data is stored in self.svc["sc_svc_dec"].
        """
        overlap_genes = list(self.st_adata.var_names.intersection(self.sc_ref_adata.var_names))
        st_adata_common = self.st_adata[:, overlap_genes]
        sc.pp.normalize_total(st_adata_common, target_sum=1e4)
        cell_contributions = st_adata_common.obsm["Level1"].values if hasattr(st_adata_common.obsm["Level1"], 'values') else st_adata_common.obsm["Level1"]

        sc.pp.normalize_total(self.st_adata, target_sum=1e4)
        sc.pp.normalize_total(self.sc_ref_adata, target_sum=1e4)
        self.spot_sr.run(self)
        key_type = "clusters"
        if key_type not in self.sc_ref_adata.obs.columns:
            self.sc_ref_adata.obs[key_type] = self.sc_ref_adata.obs["Level1"].astype(str)
        type_list = sorted(list(self.sc_ref_adata.obs[key_type].unique().astype(str)))
        self.logger.info(f'There are {len(type_list)} cell types: {type_list}')
        sc_ref_all = construct_sc_ref(self.sc_ref_adata, key_type=key_type, type_list=type_list)
        sc_ref_all = sc_ref_all.loc[:, overlap_genes]
        type_list = sorted(list(sc_ref_all.index))
        # Normalize separators so category matching is robust to mixed
        # encodings like "Mono/Macro" vs "Mono_Macro".
        norm_type_list = [str(t).replace("/", "_") for t in type_list]
        norm_type_to_idx = {name: idx for idx, name in enumerate(norm_type_list)}
        self.svc_obs["cell_type"] = self.svc_obs["cell_type"].astype(str).str.replace("/", "_", regex=False)
        spots = self.svc_obs['spot_name'].unique()

        spot_to_idx = {spot: idx for idx, spot in enumerate(spots)}
        self.logger.info("Using simple allocation method...")

        adata_spot = st_adata_common.copy()
        X = adata_spot.X if type(adata_spot.X) is np.ndarray else adata_spot.X.toarray()

        pc_mode = posterior_conditioning_mode(self.config)
        pc_beta = getattr(self.config, "posterior_conditioning_beta", 1.0) if pc_mode != "off" else 1.0
        self.logger.info(
            "Using posterior-conditioned closed-form reference allocation "
            "(mode=%s, posterior_key=Level1, beta=%s)",
            pc_mode,
            pc_beta,
        )
        Y = posterior_reference_allocation(
            X,
            cell_contributions,
            sc_ref_all.values,
            beta=pc_beta,
        )

        spot_indices = np.array([spot_to_idx[spot] for spot in self.svc_obs['spot_name']])
        missing_types = sorted(set(self.svc_obs["cell_type"]) - set(norm_type_to_idx))
        if missing_types:
            raise ValueError(f"Missing cell types in reference index: {missing_types}")
        type_indices = np.array([norm_type_to_idx[t] for t in self.svc_obs['cell_type']])

        SVC_X = Y[spot_indices, :, type_indices]
        self.logger.info(f"Extracted SVC expressions using simple allocation method")

        SVC_X_raw = np.asarray(SVC_X, dtype=np.float64)
        SVC_X_graphagg = None
        if bool(getattr(self.config, "rec_graph_agg_enabled", False)):
            self.logger.info("SR graph aggregation enabled: building additional graph-smoothed output")
            SVC_X_graphagg = self._apply_graph_aggregation(SVC_X_raw)
        else:
            self.logger.info("SR graph aggregation disabled: only raw output will be evaluated")

        SVC_X_raw = SVC_X_raw / (np.sum(SVC_X_raw, axis=1, keepdims=True) + 1e-10) * 1e4
        if SVC_X_graphagg is not None:
            SVC_X_graphagg = SVC_X_graphagg / (np.sum(SVC_X_graphagg, axis=1, keepdims=True) + 1e-10) * 1e4

        self.logger.info(f"Number of cells processed: {len(self.svc_obs)}")
        self.logger.info(f"Number of unique spots: {len(spots)}")
        self.logger.info(f"Shape of raw SVC_X: {SVC_X_raw.shape}")

        self.svc["sc_svc_dec"] = self._build_svc_adata(SVC_X_raw, st_adata_common.var_names)
        self.svc["sc_svc_dec"].uns["posterior_conditioning"] = {
            "mode": pc_mode,
            "posterior_key": "Level1",
            "operator": "closed_form_reference_allocation",
            "beta": float(pc_beta),
        }
        if SVC_X_graphagg is not None:
            self.svc["sc_svc_dec_graphagg"] = self._build_svc_adata(SVC_X_graphagg, st_adata_common.var_names)
            self.svc["sc_svc_dec_graphagg"].uns["posterior_conditioning"] = {
                "mode": pc_mode,
                "posterior_key": "Level1",
                "operator": "closed_form_reference_allocation_plus_graph_aggregation",
                "beta": float(pc_beta),
            }

    def _build_svc_adata(self, X, var_names):
        svc_adata = sc.AnnData(X)
        svc_adata.var_names = var_names
        svc_adata.obs = self.svc_obs.copy()
        svc_adata.obs.set_index("cell_id", inplace=True)
        return svc_adata

    def _apply_graph_aggregation(self, SVC_X):
        """Apply optional OT-based graph aggregation to SR virtual cells.

        The implementation mirrors the application-time SR graph smoothing but
        is kept optional in benchmark mode so raw vs. graph-aggregated metrics
        can be compared under the same noisy input.
        """
        n_cells = SVC_X.shape[0]
        if n_cells <= 1:
            self.logger.info("Skipping graph aggregation due to small cell count")
            return SVC_X.copy()

        cell_types = self.svc_obs["cell_type"].astype(str).to_numpy()
        unique_types = np.unique(cell_types)
        spatial_xy = self.svc_obs[["x", "y"]].to_numpy(dtype=np.float64)
        SVC_X_smoothed = SVC_X.copy()

        for cell_type in unique_types:
            idx = np.where(cell_types == cell_type)[0]
            if idx.size < 50:
                self.logger.info(f"cell type: {cell_type}, has too few cells, skip graph aggregation")
                continue

            adata_cell = sc.AnnData(SVC_X[idx].copy())
            adata_cell.obsm["spatial"] = spatial_xy[idx]
            adjacent_matrix = get_adjacency_graph(
                adata_cell,
                data_type="sc_app",
                neighbors_method=self.config.rec_graph_method,
                alpha=self.config.rec_graph_alpha,
                gene_neighbor_num=self.config.rec_graph_exp_neighbor_num,
                spatial_neighbor_num=self.config.rec_graph_spatial_neighbor_num,
            )

            n_ct = idx.size
            K = min(int(self.config.rec_graph_n_neighbors), n_ct)
            if K <= 0:
                continue

            cost_matrix = np.zeros((n_ct, K), dtype=SVC_X.dtype)
            neighbor_idx_matrix = np.repeat(np.arange(n_ct, dtype=np.int32)[:, None], K, axis=1)
            neighbor_margin_expr = np.zeros(K, dtype=SVC_X.dtype)
            cell_gene_mean = np.asarray(adata_cell.X).mean(axis=1)

            for i in range(n_ct):
                row = adjacent_matrix.getrow(i)
                if row.nnz == 0:
                    continue
                data = row.data
                ridx = row.indices
                take = min(K, data.size)
                if take <= 0:
                    continue
                if data.size > take:
                    top_idx = np.argpartition(-data, kth=take - 1)[:take]
                    top_idx = top_idx[np.argsort(-data[top_idx])]
                else:
                    top_idx = np.argsort(-data)
                sel_idx = ridx[top_idx]
                sel_data = data[top_idx]
                cost_matrix[i, :take] = sel_data
                neighbor_idx_matrix[i, :take] = sel_idx.astype(np.int32)
                neighbor_margin_expr[:take] += cell_gene_mean[sel_idx]

            mu = np.ravel(np.asarray(adata_cell.X).sum(axis=1))
            nu = neighbor_margin_expr
            if not (np.any(mu) and np.any(nu)):
                self.logger.info(f"cell type: {cell_type}, skip graph aggregation due to empty marginals")
                continue

            cm_max = float(cost_matrix.max())
            if cm_max <= 0:
                cm_max = 1.0
            T_transform = ot.unbalanced.sinkhorn_unbalanced(
                nu,
                mu,
                cost_matrix.T / cm_max,
                reg=self.config.rec_pot_reg,
                reg_m=self.config.rec_pot_reg_m,
                reg_type=self.config.rec_pot_reg_type,
                verbose=False,
                numItermax=5000,
            )

            adata_cell = self.graph_aggregate.run(
                adata=adata_cell,
                neighbor_idx_matrix=neighbor_idx_matrix,
                coupling_matrix=T_transform,
            )
            SVC_X_smoothed[idx] = np.asarray(adata_cell.X)

        return SVC_X_smoothed
