#!/usr/bin/env python3
"""Prepare and verify the pre-transform executed-notebook gallery."""

from __future__ import annotations

import argparse
import base64
import hashlib
import json
import re
import subprocess
import zipfile
from pathlib import Path, PurePosixPath
from urllib.parse import unquote, urlsplit
from urllib.request import urlopen


ROOT = Path(__file__).resolve().parents[1]
RELEASE = "0.1.0rc1"
BUNDLE_FILENAME = f"revise-{RELEASE}-gallery.zip"
STAGING = ROOT / f"release/{RELEASE}/gallery-staging"
MANIFEST = ROOT / f"release/{RELEASE}/gallery-manifest.source.json"
FIXED_ZIP_TIME = (1980, 1, 1, 0, 0, 0)

SOURCE_NOTEBOOKS = (
    "application_sc_SVC_analysis_case.ipynb",
    "reproduce/benchmark/batch_benchmark.ipynb",
    "reproduce/benchmark/imputation_benchmark.ipynb",
    "reproduce/benchmark/seg_benchmark.ipynb",
    "reproduce/benchmark/spot_benchmark.ipynb",
    "reproduce/case/sc_SVC_case_Fibroblast_analysis.ipynb",
    "reproduce/case/sc_SVC_case_Fibroblast_recon.ipynb",
    "reproduce/case/sc_SVC_case_Monocyte_analysis.ipynb",
    "reproduce/case/sc_SVC_case_Monocyte_recon.ipynb",
    "reproduce/case/sc_SVC_case_T_analysis.ipynb",
    "reproduce/case/sc_SVC_case_T_recon.ipynb",
    "reproduce/case/sc_SVC_case_Visium_mouse_brain.ipynb",
    "reproduce/case/sp_SVC_case.ipynb",
)

PREVIEW_VIEWS = (
    (
        "docs/benchmark/batch_benchmark.rst",
        "reproduce/benchmark/batch_benchmark.ipynb",
        "Batch-effect benchmark preview",
    ),
    (
        "docs/benchmark/imputation_benchmark.rst",
        "reproduce/benchmark/imputation_benchmark.ipynb",
        "Gene-imputation benchmark preview",
    ),
    (
        "docs/benchmark/seg_benchmark.rst",
        "reproduce/benchmark/seg_benchmark.ipynb",
        "Segmentation benchmark preview",
    ),
    (
        "docs/benchmark/spot_benchmark.rst",
        "reproduce/benchmark/spot_benchmark.ipynb",
        "Spot-size benchmark preview",
    ),
    (
        "docs/case/sc_SVC_case_Fibroblast.rst",
        "reproduce/case/sc_SVC_case_Fibroblast_analysis.ipynb",
        "Fibroblast application preview",
    ),
    (
        "docs/case/sc_SVC_case_Monocyte.rst",
        "reproduce/case/sc_SVC_case_Monocyte_analysis.ipynb",
        "Monocyte application preview",
    ),
    (
        "docs/case/sc_SVC_case_T.rst",
        "reproduce/case/sc_SVC_case_T_analysis.ipynb",
        "T-cell application preview",
    ),
    (
        "docs/case/sc_SVC_case_Visium_mouse_brain.rst",
        "reproduce/case/sc_SVC_case_Visium_mouse_brain.ipynb",
        "sST mouse-brain application preview",
    ),
    (
        "docs/case/sp_SVC_case.rst",
        "reproduce/case/sp_SVC_case.ipynb",
        "hST application preview",
    ),
)


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _git(root: Path, *args: str, text: bool = False):
    result = subprocess.run(
        ["git", *args],
        cwd=root,
        capture_output=True,
        text=text,
        check=False,
    )
    if result.returncode:
        raise ValueError(f"Git gallery snapshot command failed: {' '.join(args)}")
    return result.stdout


def _source_commit(root: Path) -> str:
    commit = _git(root, "rev-parse", "HEAD", text=True).strip()
    if not re.fullmatch(r"[0-9a-f]{40}", commit):
        raise ValueError("gallery source commit must be a full Git SHA")
    return commit


def _tree_entries(root: Path, commit: str) -> dict[str, tuple[str, str]]:
    raw = _git(
        root,
        "ls-tree",
        "-r",
        "-z",
        commit,
        "--",
        "application_sc_SVC_analysis_case.ipynb",
        "reproduce",
    )
    entries = {}
    for record in raw.split(b"\0"):
        if not record:
            continue
        header, separator, raw_path = record.partition(b"\t")
        if not separator:
            raise ValueError("invalid Git tree record in gallery snapshot")
        mode, object_type, blob = header.decode("ascii").split()
        path = raw_path.decode("utf-8")
        if path.endswith(".ipynb"):
            entries[path] = (mode, blob if object_type == "blob" else "")
    if tuple(sorted(entries)) != SOURCE_NOTEBOOKS:
        raise ValueError("pinned Git snapshot does not contain the exact 13 notebooks")
    for path, (mode, blob) in entries.items():
        if mode != "100644" or not blob:
            raise ValueError(f"gallery source must be a regular file: {path}")
    return entries


def _notebook_paths(root: Path) -> tuple[str, ...]:
    paths = ["application_sc_SVC_analysis_case.ipynb"]
    paths.extend(
        path.relative_to(root).as_posix()
        for path in (root / "reproduce").glob("**/*.ipynb")
    )
    return tuple(sorted(paths))


def _has_outputs(content: bytes, path: str) -> bool:
    try:
        notebook = json.loads(content.decode("utf-8"))
    except (UnicodeDecodeError, json.JSONDecodeError) as exc:
        raise ValueError(f"invalid gallery notebook: {path}") from exc
    cells = notebook.get("cells")
    if not isinstance(cells, list):
        raise ValueError(f"invalid gallery notebook cells: {path}")
    return any(
        isinstance(cell, dict)
        and cell.get("cell_type") == "code"
        and isinstance(cell.get("outputs"), list)
        and bool(cell["outputs"])
        for cell in cells
    )


def snapshot_source_inventory(
    root: Path, commit: str, *, require_worktree: bool = True
) -> tuple[list[dict], dict[str, bytes]]:
    if not re.fullmatch(r"[0-9a-f]{40}", commit):
        raise ValueError("gallery source commit must be a full Git SHA")
    entries = _tree_entries(root, commit)
    contents = {
        path: _git(root, "show", f"{commit}:{path}") for path in SOURCE_NOTEBOOKS
    }
    for path, content in contents.items():
        if not _has_outputs(content, path):
            raise ValueError(f"gallery source notebook has no executed outputs: {path}")
    if require_worktree:
        if _notebook_paths(root) != SOURCE_NOTEBOOKS:
            raise ValueError(
                "worktree notebook inventory differs from the fixed 13 paths"
            )
        for path, content in contents.items():
            worktree = root / path
            if (
                not worktree.is_file()
                or worktree.is_symlink()
                or worktree.read_bytes() != content
            ):
                raise ValueError(
                    f"gallery source notebook differs from pinned Git snapshot: {path}"
                )
    inventory = [
        {"path": path, "sha256": hashlib.sha256(contents[path]).hexdigest()}
        for path in SOURCE_NOTEBOOKS
    ]
    return inventory, contents


def _canonical_paths(root: Path) -> tuple[Path, Path]:
    release = root.resolve() / f"release/{RELEASE}"
    return release / "gallery-staging", release / "gallery-manifest.source.json"


def _write_zip(contents: dict[str, bytes], output: Path) -> None:
    temporary = output.with_suffix(".zip.tmp")
    with zipfile.ZipFile(
        temporary, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=9
    ) as archive:
        for path in SOURCE_NOTEBOOKS:
            info = zipfile.ZipInfo(path, FIXED_ZIP_TIME)
            info.compress_type = zipfile.ZIP_DEFLATED
            info.create_system = 3
            info.external_attr = 0o100644 << 16
            archive.writestr(info, contents[path])
    temporary.replace(output)


def prepare_gallery(
    *,
    root: Path,
    staging_dir: Path,
    manifest_path: Path,
    source_commit: str | None = None,
) -> dict:
    root = root.resolve()
    staging_dir = staging_dir.resolve()
    manifest_path = manifest_path.resolve()
    expected_staging, expected_manifest = _canonical_paths(root)
    if staging_dir != expected_staging or manifest_path != expected_manifest:
        raise ValueError(
            "gallery output paths must use the canonical release staging layout"
        )
    commit = source_commit or _source_commit(root)
    inventory, contents = snapshot_source_inventory(root, commit)
    staging_dir.mkdir(parents=True, exist_ok=True)
    bundle_path = staging_dir / BUNDLE_FILENAME
    _write_zip(contents, bundle_path)
    manifest = {
        "schema_version": 1,
        "release": RELEASE,
        "state": "local_prepared_external_preservation_pending",
        "source_commit": commit,
        "planned_destination": {
            "service": "zenodo",
            "filename": BUNDLE_FILENAME,
        },
        "notebooks": inventory,
        "bundle": {
            "filename": BUNDLE_FILENAME,
            "local_staging_path": bundle_path.relative_to(root).as_posix(),
            "sha256": sha256_file(bundle_path),
            "size": bundle_path.stat().st_size,
        },
    }
    manifest_path.write_text(
        json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    verify_local_bundle(root=root, manifest_path=manifest_path)
    return manifest


def _load_json(path: Path) -> dict:
    try:
        value = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, UnicodeDecodeError, json.JSONDecodeError) as exc:
        raise ValueError(f"invalid gallery JSON: {path}") from exc
    if not isinstance(value, dict):
        raise ValueError("gallery JSON must be an object")
    return value


def _valid_sha(value: object) -> bool:
    return isinstance(value, str) and bool(re.fullmatch(r"[0-9a-f]{64}", value))


def _validate_manifest(manifest: dict) -> None:
    if set(manifest) != {
        "bundle",
        "notebooks",
        "planned_destination",
        "release",
        "schema_version",
        "source_commit",
        "state",
    }:
        raise ValueError("gallery manifest fields are invalid")
    if (
        manifest["schema_version"] != 1
        or manifest["release"] != RELEASE
        or manifest["state"] != "local_prepared_external_preservation_pending"
        or not re.fullmatch(r"[0-9a-f]{40}", manifest["source_commit"])
    ):
        raise ValueError("gallery manifest identity is invalid")
    if manifest["planned_destination"] != {
        "service": "zenodo",
        "filename": BUNDLE_FILENAME,
    }:
        raise ValueError("gallery planned destination is invalid")
    notebooks = manifest["notebooks"]
    if not isinstance(notebooks, list) or [
        item.get("path") for item in notebooks
    ] != list(SOURCE_NOTEBOOKS):
        raise ValueError("gallery manifest must list the exact 13 notebooks")
    if any(
        not isinstance(item, dict)
        or set(item) != {"path", "sha256"}
        or not _valid_sha(item["sha256"])
        for item in notebooks
    ):
        raise ValueError("gallery notebook declaration is invalid")
    bundle = manifest["bundle"]
    if (
        not isinstance(bundle, dict)
        or set(bundle) != {"filename", "local_staging_path", "sha256", "size"}
        or bundle["filename"] != BUNDLE_FILENAME
        or bundle["local_staging_path"]
        != f"release/{RELEASE}/gallery-staging/{BUNDLE_FILENAME}"
        or not _valid_sha(bundle["sha256"])
        or not isinstance(bundle["size"], int)
        or bundle["size"] <= 0
    ):
        raise ValueError("gallery bundle declaration is invalid")


def verify_local_bundle(*, root: Path, manifest_path: Path) -> dict:
    root = root.resolve()
    manifest = _load_json(manifest_path)
    _validate_manifest(manifest)
    snapshot, _contents = snapshot_source_inventory(
        root, manifest["source_commit"], require_worktree=False
    )
    if manifest["notebooks"] != snapshot:
        raise ValueError("gallery manifest does not match the pinned Git snapshot")
    bundle = manifest["bundle"]
    bundle_path = root / bundle["local_staging_path"]
    if not bundle_path.is_file():
        raise ValueError("gallery bundle is missing")
    if bundle_path.stat().st_size != bundle["size"]:
        raise ValueError("gallery bundle size mismatch")
    if sha256_file(bundle_path) != bundle["sha256"]:
        raise ValueError("gallery bundle SHA-256 mismatch")
    declared = {item["path"]: item["sha256"] for item in manifest["notebooks"]}
    with zipfile.ZipFile(bundle_path) as archive:
        if tuple(archive.namelist()) != SOURCE_NOTEBOOKS:
            raise ValueError("gallery bundle member inventory mismatch")
        for path in SOURCE_NOTEBOOKS:
            if hashlib.sha256(archive.read(path)).hexdigest() != declared[path]:
                raise ValueError(f"gallery bundle member SHA-256 mismatch: {path}")
    return manifest


def _validate_zenodo_locator(locator: str) -> None:
    parsed = urlsplit(locator)
    parts = [unquote(part) for part in parsed.path.split("/") if part]
    if not (
        parsed.scheme == "https"
        and parsed.hostname == "zenodo.org"
        and parsed.username is None
        and parsed.password is None
        and len(parts) == 4
        and parts[0] == "records"
        and parts[1].isdigit()
        and parts[2] == "files"
        and parts[3] == BUNDLE_FILENAME
    ):
        raise ValueError("an immutable Zenodo file locator is required")


def download_readback_evidence(
    *, root: Path, manifest_path: Path, locator: str, opener=urlopen
) -> dict:
    root = root.resolve()
    staging, expected_manifest = _canonical_paths(root)
    if manifest_path.resolve() != expected_manifest:
        raise ValueError("read-back requires the canonical gallery source manifest")
    output = staging / "external-readback.json"
    manifest = verify_local_bundle(root=root, manifest_path=manifest_path)
    _validate_zenodo_locator(locator)
    digest = hashlib.sha256()
    size = 0
    with opener(locator) as response:
        for chunk in iter(lambda: response.read(1024 * 1024), b""):
            size += len(chunk)
            digest.update(chunk)
    bundle = manifest["bundle"]
    if size != bundle["size"] or digest.hexdigest() != bundle["sha256"]:
        raise ValueError("Zenodo read-back does not match the frozen gallery bundle")
    evidence = {
        "release": RELEASE,
        "locator": locator,
        "size": size,
        "sha256": digest.hexdigest(),
        "source_manifest_sha256": sha256_file(manifest_path),
        "acquisition": "direct_https_readback",
    }
    temporary = output.with_suffix(".json.tmp")
    temporary.write_text(
        json.dumps(evidence, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    temporary.replace(output)
    return evidence


def _first_png(content: bytes, path: str) -> bytes:
    notebook = json.loads(content.decode("utf-8"))
    for cell in notebook["cells"]:
        for output in cell.get("outputs", []):
            data = output.get("data", {})
            encoded = data.get("image/png") if isinstance(data, dict) else None
            if isinstance(encoded, list):
                encoded = "".join(encoded)
            if isinstance(encoded, str):
                image = base64.b64decode(encoded, validate=True)
                if image.startswith(b"\x89PNG\r\n\x1a\n"):
                    return image
    raise ValueError(f"preview source has no valid embedded PNG: {path}")


def _preview_rst(title: str, source: str, image_name: str, bundle: dict) -> bytes:
    text = f"""{title}
{'=' * len(title)}

.. note::

   This is a selected stored-output preview from a historical executed notebook.
   It is not a reconstruction result reproduced by REVISE {RELEASE}.

.. figure:: ../_static/gallery/{image_name}
   :width: 100%
   :alt: {title}

   Selected stored-output preview from ``{source}``.

Preserved source
----------------

The complete notebook is frozen in ``{bundle['filename']}``
(``sha256:{bundle['sha256']}``). Its immutable external locator is pending
owner authorization and read-back verification. See
:doc:`Candidate limitations <../source/limitations>` before interpreting this
historical figure.
"""
    return text.encode("utf-8")


def prepare_static_previews(
    *, root: Path, manifest_path: Path, output_dir: Path
) -> dict:
    root = root.resolve()
    output_dir = output_dir.resolve()
    if output_dir != _canonical_paths(root)[0] / "static-preview":
        raise ValueError("static previews must use canonical ignored staging")
    manifest = _load_json(manifest_path)
    _validate_manifest(manifest)
    declared = {item["path"]: item["sha256"] for item in manifest["notebooks"]}
    views = []
    output_dir.mkdir(parents=True, exist_ok=True)
    for rst_path, source, title in PREVIEW_VIEWS:
        content = _git(root, "show", f"{manifest['source_commit']}:{source}")
        if hashlib.sha256(content).hexdigest() != declared[source]:
            raise ValueError(f"preview source differs from manifest: {source}")
        image_path = f"docs/_static/gallery/{PurePosixPath(rst_path).stem}.png"
        files = {
            rst_path: _preview_rst(
                title, source, PurePosixPath(image_path).name, manifest["bundle"]
            ),
            image_path: _first_png(content, source),
        }
        for path, data in files.items():
            destination = output_dir / path
            destination.parent.mkdir(parents=True, exist_ok=True)
            destination.write_bytes(data)
        views.append(
            {
                "source_notebook": source,
                "rst": rst_path,
                "image": image_path,
            }
        )
    verify_static_previews(
        root=root,
        manifest_path=manifest_path,
        preview_dir=output_dir,
    )
    return {"state": "preview_only", "install_allowed": False, "views": views}


def verify_static_previews(
    *, root: Path, manifest_path: Path, preview_dir: Path
) -> dict:
    root = root.resolve()
    preview_dir = preview_dir.resolve()
    if preview_dir != _canonical_paths(root)[0] / "static-preview":
        raise ValueError("static previews must use canonical ignored staging")
    manifest = verify_local_bundle(root=root, manifest_path=manifest_path)
    declared = {item["path"]: item["sha256"] for item in manifest["notebooks"]}
    expected_files = {}
    views = []
    for rst_path, source, title in PREVIEW_VIEWS:
        content = _git(root, "show", f"{manifest['source_commit']}:{source}")
        if hashlib.sha256(content).hexdigest() != declared[source]:
            raise ValueError(f"preview source differs from manifest: {source}")
        image_path = f"docs/_static/gallery/{PurePosixPath(rst_path).stem}.png"
        expected_files[rst_path] = _preview_rst(
            title, source, PurePosixPath(image_path).name, manifest["bundle"]
        )
        expected_files[image_path] = _first_png(content, source)
        views.append(
            {"source_notebook": source, "rst": rst_path, "image": image_path}
        )
    actual_paths = sorted(
        path.relative_to(preview_dir).as_posix()
        for path in preview_dir.glob("**/*")
        if path.is_file()
    )
    if actual_paths != sorted(expected_files):
        raise ValueError("static preview staging must contain the exact 18 files")
    for path, expected in expected_files.items():
        if (preview_dir / path).read_bytes() != expected:
            raise ValueError(f"static preview differs from pinned output: {path}")
    return {"state": "preview_only", "install_allowed": False, "views": views}


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "command",
        choices=(
            "prepare",
            "verify-local",
            "prepare-previews",
            "verify-previews",
            "verify-readback",
        ),
    )
    parser.add_argument("--locator")
    args = parser.parse_args()
    if args.command == "prepare":
        prepare_gallery(root=ROOT, staging_dir=STAGING, manifest_path=MANIFEST)
    elif args.command == "verify-local":
        verify_local_bundle(root=ROOT, manifest_path=MANIFEST)
    elif args.command == "prepare-previews":
        prepare_static_previews(
            root=ROOT, manifest_path=MANIFEST, output_dir=STAGING / "static-preview"
        )
    elif args.command == "verify-previews":
        verify_static_previews(
            root=ROOT,
            manifest_path=MANIFEST,
            preview_dir=STAGING / "static-preview",
        )
    else:
        if not args.locator:
            parser.error("verify-readback requires --locator")
        download_readback_evidence(
            root=ROOT,
            manifest_path=MANIFEST,
            locator=args.locator,
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
