from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Dict, Optional, Union

from anndata import AnnData, read_h5ad

from revise.io.input_bundle import REVISEDataBundle
from revise.io.spatialdata_service import SpatialDataService


@dataclass
class _LoadedAnnData:
    adata: AnnData
    sdata: Any = None
    metadata: Dict[str, Any] = field(default_factory=dict)


class REVISEInputService:
    """Normalize user inputs into the AnnData contract used by REVISE.

    The service deliberately keeps H5AD as the default read path. SpatialData is
    activated only for ST data when requested explicitly, or when `auto` sees a
    `.zarr` SpatialData store. This preserves existing benchmark/application
    behavior while adding a clean compatibility point for the spatial ecosystem.
    """

    def __init__(self, io_config: Optional[Dict[str, Any]] = None, logger=None):
        self.io_config = dict(io_config or {})
        self.logger = logger

    @classmethod
    def from_context(cls, ctx) -> "REVISEInputService":
        return cls(io_config=ctx.io, logger=ctx.logger)

    def read_st_adata(self, path: Union[str, Path]) -> AnnData:
        return self._read_role(path, role="st").adata

    def read_sc_ref_adata(self, path: Union[str, Path]) -> AnnData:
        return self._read_role(path, role="sc_ref").adata

    def read_real_adata(self, path: Union[str, Path]) -> AnnData:
        return self._read_role(path, role="gt").adata

    def load_bundle(
        self,
        *,
        st_path: Union[str, Path],
        sc_ref_path: Union[str, Path],
        real_st_path: Optional[Union[str, Path]] = None,
    ) -> REVISEDataBundle:
        st_loaded = self._read_role(st_path, role="st")
        sc_loaded = self._read_role(sc_ref_path, role="sc_ref")
        real_loaded = self._read_role(real_st_path, role="gt") if real_st_path is not None else None
        source_report = {
            "st": st_loaded.metadata,
            "sc_ref": sc_loaded.metadata,
        }
        if real_loaded is not None:
            source_report["gt"] = real_loaded.metadata
        return REVISEDataBundle(
            st_adata=st_loaded.adata,
            sc_ref_adata=sc_loaded.adata,
            real_st_adata=real_loaded.adata if real_loaded is not None else None,
            sdata=st_loaded.sdata,
            coordinate_system=self.io_config.get("spatialdata_coordinate_system", "global"),
            source_report=source_report,
        )

    def _read_role(self, path: Union[str, Path], *, role: str) -> _LoadedAnnData:
        input_format = self._resolve_input_format(path, role=role)
        if input_format == "spatialdata":
            return self._read_spatialdata_st(path)
        if input_format != "h5ad":
            raise ValueError(
                f"Unsupported input format {input_format!r} for role {role!r}; "
                "expected 'h5ad', 'spatialdata', or 'auto'."
            )
        adata = read_h5ad(path)
        return _LoadedAnnData(
            adata=adata,
            metadata={
                "format": "h5ad",
                "path": str(path),
                "role": role,
            },
        )

    def _resolve_input_format(self, path: Union[str, Path], *, role: str) -> str:
        if role != "st":
            return str(self.io_config.get(f"{role}_input_format", "h5ad")).lower()

        configured = str(self.io_config.get("input_format", "h5ad")).lower()
        if configured == "auto":
            spatial_path = self._spatialdata_path(path)
            if self._looks_like_spatialdata_store(spatial_path):
                return "spatialdata"
            return "h5ad"
        return configured

    def _read_spatialdata_st(self, path: Union[str, Path]) -> _LoadedAnnData:
        spatial_path = self._spatialdata_path(path)
        reader = str(self.io_config.get("spatialdata_reader", "zarr")).lower()
        if reader not in {"zarr", "auto"}:
            raise ValueError(
                "Only SpatialData Zarr stores are supported in this initial service layer. "
                f"Received io.spatialdata_reader={reader!r}."
            )

        result = SpatialDataService(logger=self.logger).read_table(
            spatial_path,
            table_key=self.io_config.get("spatialdata_table"),
            spatial_element_key=self.io_config.get("spatialdata_spatial_element"),
            coordinate_system=str(self.io_config.get("spatialdata_coordinate_system", "global")),
        )
        return _LoadedAnnData(adata=result.adata, sdata=result.sdata, metadata=result.metadata)

    def _spatialdata_path(self, fallback_path: Union[str, Path]) -> Union[str, Path]:
        return self.io_config.get("spatialdata_path") or fallback_path

    @staticmethod
    def _looks_like_spatialdata_store(path: Union[str, Path]) -> bool:
        path_str = str(path)
        return path_str.endswith(".zarr")
