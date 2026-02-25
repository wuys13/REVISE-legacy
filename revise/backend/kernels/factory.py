from __future__ import annotations

from typing import Dict, Type

from revise.backend.kernels.base import BaseKernel
from revise.backend.kernels.gene_impute import GeneImputeKernel
from revise.backend.kernels.gene_uncertainty import GeneUncertaintyKernel
from revise.backend.kernels.global_anchoring import GlobalAnchoringKernel
from revise.backend.kernels.graph_aggregate import GraphAggregateKernel
from revise.backend.kernels.graph_cluster import GraphClusterKernel
from revise.backend.kernels.seg_evaluate import SegEvaluateKernel
from revise.backend.kernels.spot_sr import SpotSrKernel


KERNEL_REGISTRY: Dict[str, Type[BaseKernel]] = {
    "global_anchoring": GlobalAnchoringKernel,
    "graph_aggregate": GraphAggregateKernel,
    "graph_cluster": GraphClusterKernel,
    "spot_sr": SpotSrKernel,
    "gene_impute": GeneImputeKernel,
    "gene_uncertainty": GeneUncertaintyKernel,
    "seg_evaluate": SegEvaluateKernel,
}


def build_kernel(kernel_name: str, config, logger=None) -> BaseKernel:
    if kernel_name not in KERNEL_REGISTRY:
        raise KeyError(f"Unknown backend kernel: {kernel_name}")
    return KERNEL_REGISTRY[kernel_name](config=config, logger=logger)
