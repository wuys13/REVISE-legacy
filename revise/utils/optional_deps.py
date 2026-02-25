from __future__ import annotations

import sys
import types


def ensure_gseapy_stub() -> None:
    """Provide a lightweight gseapy stub when optional dependency is missing.

    This keeps reconstruction flows importable in minimal environments where
    pathway enrichment APIs are not needed.
    """
    try:
        import gseapy  # noqa: F401
        return
    except ModuleNotFoundError:
        pass

    if "gseapy" in sys.modules:
        return

    stub = types.ModuleType("gseapy")

    def _missing(*args, **kwargs):  # pragma: no cover - runtime guard
        raise ModuleNotFoundError(
            "gseapy is required for pathway enrichment features. "
            "Install it to use enrichment-related analysis methods."
        )

    stub.enrichr = _missing
    stub.enrichment_map = _missing
    sys.modules["gseapy"] = stub
