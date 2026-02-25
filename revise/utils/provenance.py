from __future__ import annotations

import hashlib
import json
from importlib.metadata import PackageNotFoundError
from importlib.metadata import version as pkg_version
from pathlib import Path
from typing import Any, Dict, Iterable


def hash_jsonable(payload: Dict[str, Any]) -> str:
    serialized = json.dumps(payload, sort_keys=True, ensure_ascii=False, default=str)
    return hashlib.sha256(serialized.encode("utf-8")).hexdigest()


def fingerprint_paths(paths: Iterable[str | None]) -> str:
    dig = hashlib.sha256()
    for raw in sorted({p for p in paths if p}):
        path = Path(raw)
        if path.exists():
            stat = path.stat()
            dig.update(str(path.resolve()).encode("utf-8"))
            dig.update(str(stat.st_size).encode("utf-8"))
            dig.update(str(stat.st_mtime_ns).encode("utf-8"))
        else:
            dig.update(str(raw).encode("utf-8"))
            dig.update(b"::missing")
    return dig.hexdigest()


def collect_package_versions(packages: Iterable[str]) -> Dict[str, str]:
    out: Dict[str, str] = {}
    for name in packages:
        try:
            out[name] = pkg_version(name)
        except PackageNotFoundError:
            out[name] = "not-installed"
    return out


def write_json(path: Path, payload: Dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8") as f:
        json.dump(payload, f, indent=2, ensure_ascii=False, default=str)
