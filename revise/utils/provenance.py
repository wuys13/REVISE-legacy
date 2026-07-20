from __future__ import annotations

import hashlib
import json
import os
import tempfile
from contextlib import contextmanager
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


def sha256_file(path: str | Path, chunk_size: int = 1024 * 1024) -> str:
    """Return a streamed SHA-256 identity for a file."""
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(chunk_size), b""):
            digest.update(chunk)
    return digest.hexdigest()


def completed_artifact(role: str, path: str | Path) -> Dict[str, Any]:
    """Describe a file only after its write has completed successfully."""
    artifact_path = Path(path)
    return {
        "role": str(role),
        "path": str(artifact_path),
        "status": "completed",
        "size": artifact_path.stat().st_size,
        "sha256": sha256_file(artifact_path),
    }


def effective_run_status(
    manifest: Dict[str, Any],
    *,
    process_alive: bool,
) -> str:
    """Interpret a stale running envelope without rewriting recorded history."""
    recorded = str(manifest.get("run", {}).get("status", "unknown"))
    if recorded == "running" and not process_alive:
        return "incomplete"
    return recorded


@contextmanager
def exclusive_run_directory(run_dir: str | Path):
    """Prevent concurrent writers and preserve an unfinished run envelope."""
    directory = Path(run_dir)
    directory.mkdir(parents=True, exist_ok=True)
    lock_path = directory / ".revise-run.lock"
    try:
        lock_path.mkdir()
    except FileExistsError as exc:
        raise RuntimeError(
            f"A REVISE run is already active in {directory}"
        ) from exc

    try:
        manifest_path = directory / "provenance.json"
        if manifest_path.exists():
            try:
                manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
            except (OSError, json.JSONDecodeError) as exc:
                raise RuntimeError(
                    f"Cannot safely replace unreadable provenance {manifest_path}"
                ) from exc
            if manifest.get("run", {}).get("status") == "running":
                raise RuntimeError(
                    f"Existing running provenance must be inspected before "
                    f"reusing {directory}"
                )
        yield
    finally:
        lock_path.rmdir()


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
    temporary_path = None
    try:
        with tempfile.NamedTemporaryFile(
            mode="w",
            encoding="utf-8",
            dir=path.parent,
            prefix=f".{path.name}.",
            suffix=".tmp",
            delete=False,
        ) as handle:
            temporary_path = Path(handle.name)
            json.dump(
                payload,
                handle,
                indent=2,
                ensure_ascii=False,
                default=str,
            )
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(temporary_path, path)
    except BaseException:
        if temporary_path is not None:
            temporary_path.unlink(missing_ok=True)
        raise
