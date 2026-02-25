from revise.analysis.metrics import compute_clustering_metrics
from revise.analysis.metrics import compute_metric

__all__ = [
    "compute_metric",
    "compute_clustering_metrics",
    "ScSVCAnalysisService",
    "SpSVCAnalysisService",
]


def __getattr__(name):
    if name in {"ScSVCAnalysisService", "SpSVCAnalysisService"}:
        from revise.analysis.services import ScSVCAnalysisService, SpSVCAnalysisService

        return {"ScSVCAnalysisService": ScSVCAnalysisService, "SpSVCAnalysisService": SpSVCAnalysisService}[name]
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
