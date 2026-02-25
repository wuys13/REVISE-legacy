from __future__ import annotations

from datetime import datetime
from pathlib import Path


def build_run_dir(output_root: str, sample_name: str, route_key: str) -> Path:
    ts = datetime.now().strftime("%Y%m%d_%H%M%S")
    safe_route = route_key.replace(":", "__")
    return Path(output_root) / sample_name / safe_route / ts
