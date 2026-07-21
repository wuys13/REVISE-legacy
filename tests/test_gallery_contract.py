from __future__ import annotations

import importlib.util
import base64
import io
import json
import subprocess
from pathlib import Path

import pytest


ROOT = Path(__file__).resolve().parents[1]
TOOL_PATH = ROOT / "tools/gallery_bundle.py"
MANIFEST_PATH = ROOT / "release/0.1.0rc1/gallery-manifest.source.json"
PNG = (
    "iVBORw0KGgoAAAANSUhEUgAAAAEAAAABCAQAAAC1HAwCAAAAC0lEQVR4"
    "nGNgYAAAAAMAASsJTYQAAAAASUVORK5CYII="
)


def _tool():
    spec = importlib.util.spec_from_file_location("gallery_bundle", TOOL_PATH)
    assert spec and spec.loader
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _write_notebook(path: Path, *, outputs: bool = True, png: bool = False) -> None:
    if not outputs:
        output_list = []
    elif png:
        encoded = base64.b64encode(base64.b64decode(PNG) + str(path).encode()).decode()
        output_list = [
            {
                "data": {"image/png": encoded},
                "metadata": {},
                "output_type": "display_data",
            }
        ]
    else:
        output_list = [{"output_type": "stream", "text": ["preserved"]}]
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        json.dumps(
            {
                "cells": [
                    {
                        "cell_type": "code",
                        "execution_count": 1,
                        "metadata": {},
                        "outputs": output_list,
                        "source": ["print('example')"],
                    }
                ],
                "metadata": {},
                "nbformat": 4,
                "nbformat_minor": 5,
            }
        ),
        encoding="utf-8",
    )


def _commit(root: Path, message: str) -> str:
    subprocess.run(["git", "add", "."], cwd=root, check=True)
    subprocess.run(
        [
            "git",
            "-c",
            "user.name=Gallery Test",
            "-c",
            "user.email=gallery@example.invalid",
            "commit",
            "-qm",
            message,
        ],
        cwd=root,
        check=True,
    )
    return subprocess.run(
        ["git", "rev-parse", "HEAD"],
        cwd=root,
        check=True,
        text=True,
        capture_output=True,
    ).stdout.strip()


def _fixture_sources(root: Path, tool, *, preview_pngs: bool = False) -> str:
    preview_sources = {source for _rst, source, _title in tool.PREVIEW_VIEWS}
    for path in tool.SOURCE_NOTEBOOKS:
        _write_notebook(
            root / path,
            png=preview_pngs and path in preview_sources,
        )
    subprocess.run(["git", "init", "-q"], cwd=root, check=True)
    return _commit(root, "gallery fixture")


def _paths(root: Path) -> tuple[Path, Path]:
    release = root / "release/0.1.0rc1"
    return release / "gallery-staging", release / "gallery-manifest.source.json"


def test_prepare_is_deterministic_and_verifies_exact_13_members(tmp_path: Path) -> None:
    tool = _tool()
    commit = _fixture_sources(tmp_path, tool)
    staging, manifest_path = _paths(tmp_path)
    first = tool.prepare_gallery(
        root=tmp_path,
        staging_dir=staging,
        manifest_path=manifest_path,
        source_commit=commit,
    )
    first_bundle = (staging / first["bundle"]["filename"]).read_bytes()
    for path in tool.SOURCE_NOTEBOOKS:
        (tmp_path / path).touch()
    second = tool.prepare_gallery(
        root=tmp_path,
        staging_dir=staging,
        manifest_path=manifest_path,
        source_commit=commit,
    )

    assert first == second
    assert (staging / second["bundle"]["filename"]).read_bytes() == first_bundle
    assert [item["path"] for item in second["notebooks"]] == list(
        tool.SOURCE_NOTEBOOKS
    )
    assert second["state"] == "local_prepared_external_preservation_pending"
    assert second["planned_destination"] == {
        "service": "zenodo",
        "filename": tool.BUNDLE_FILENAME,
    }
    assert (
        tool.verify_local_bundle(root=tmp_path, manifest_path=manifest_path) == second
    )


def test_prepare_rejects_any_source_without_outputs(tmp_path: Path) -> None:
    tool = _tool()
    _fixture_sources(tmp_path, tool)
    _write_notebook(tmp_path / tool.SOURCE_NOTEBOOKS[-1], outputs=False)
    commit = _commit(tmp_path, "remove one output")
    staging, manifest_path = _paths(tmp_path)

    with pytest.raises(ValueError, match="has no executed outputs"):
        tool.prepare_gallery(
            root=tmp_path,
            staging_dir=staging,
            manifest_path=manifest_path,
            source_commit=commit,
        )


def test_prepare_rejects_extra_worktree_notebook(tmp_path: Path) -> None:
    tool = _tool()
    commit = _fixture_sources(tmp_path, tool)
    _write_notebook(tmp_path / "reproduce/case/extra.ipynb")
    staging, manifest_path = _paths(tmp_path)

    with pytest.raises(ValueError, match="worktree notebook inventory differs"):
        tool.prepare_gallery(
            root=tmp_path,
            staging_dir=staging,
            manifest_path=manifest_path,
            source_commit=commit,
        )


def test_prepare_rejects_changed_worktree_bytes(tmp_path: Path) -> None:
    tool = _tool()
    commit = _fixture_sources(tmp_path, tool)
    source = tmp_path / tool.SOURCE_NOTEBOOKS[-1]
    source.write_bytes(source.read_bytes() + b"changed")
    staging, manifest_path = _paths(tmp_path)

    with pytest.raises(ValueError, match="differs from pinned Git snapshot"):
        tool.prepare_gallery(
            root=tmp_path,
            staging_dir=staging,
            manifest_path=manifest_path,
            source_commit=commit,
        )


def test_prepare_rejects_symlink_in_pinned_snapshot(tmp_path: Path) -> None:
    tool = _tool()
    _fixture_sources(tmp_path, tool)
    source = tmp_path / tool.SOURCE_NOTEBOOKS[-1]
    source.unlink()
    source.symlink_to("../../../application_sc_SVC_analysis_case.ipynb")
    commit = _commit(tmp_path, "replace notebook with symlink")
    staging, manifest_path = _paths(tmp_path)

    with pytest.raises(ValueError, match="regular file"):
        tool.prepare_gallery(
            root=tmp_path,
            staging_dir=staging,
            manifest_path=manifest_path,
            source_commit=commit,
        )


def test_invalid_output_path_fails_before_writing_bundle(tmp_path: Path) -> None:
    tool = _tool()
    outside = tmp_path / "not-ignored-staging"
    with pytest.raises(ValueError, match="canonical release staging"):
        tool.prepare_gallery(
            root=tmp_path,
            staging_dir=outside,
            manifest_path=tmp_path / "manifest.json",
            source_commit="a" * 40,
        )
    assert not outside.exists()


def test_local_verification_rejects_bundle_byte_changes(tmp_path: Path) -> None:
    tool = _tool()
    commit = _fixture_sources(tmp_path, tool)
    staging, manifest_path = _paths(tmp_path)
    manifest = tool.prepare_gallery(
        root=tmp_path,
        staging_dir=staging,
        manifest_path=manifest_path,
        source_commit=commit,
    )
    bundle = staging / manifest["bundle"]["filename"]
    changed = bytearray(bundle.read_bytes())
    changed[0] ^= 1
    bundle.write_bytes(changed)

    with pytest.raises(ValueError, match="bundle SHA-256 mismatch"):
        tool.verify_local_bundle(root=tmp_path, manifest_path=manifest_path)


def test_direct_zenodo_readback_must_match_exact_bundle(tmp_path: Path) -> None:
    tool = _tool()
    commit = _fixture_sources(tmp_path, tool)
    staging, manifest_path = _paths(tmp_path)
    manifest = tool.prepare_gallery(
        root=tmp_path,
        staging_dir=staging,
        manifest_path=manifest_path,
        source_commit=commit,
    )
    bundle = (staging / manifest["bundle"]["filename"]).read_bytes()
    evidence_path = staging / "external-readback.json"

    with pytest.raises(ValueError, match="immutable Zenodo file locator"):
        tool.download_readback_evidence(
            root=tmp_path,
            manifest_path=manifest_path,
            locator="https://example.com/gallery.zip",
            opener=lambda _url: io.BytesIO(bundle),
        )

    locator = (
        "https://zenodo.org/records/123456/files/"
        "revise-0.1.0rc1-gallery.zip"
    )
    evidence = tool.download_readback_evidence(
        root=tmp_path,
        manifest_path=manifest_path,
        locator=locator,
        opener=lambda _url: io.BytesIO(bundle),
    )
    assert evidence["acquisition"] == "direct_https_readback"
    assert evidence["locator"] == locator
    assert json.loads(evidence_path.read_text(encoding="utf-8")) == evidence

    with pytest.raises(ValueError, match="does not match"):
        tool.download_readback_evidence(
            root=tmp_path,
            manifest_path=manifest_path,
            locator=locator,
            opener=lambda _url: io.BytesIO(bundle[:-1]),
        )


def test_local_verifier_binds_manifest_to_pinned_git_snapshot(tmp_path: Path) -> None:
    tool = _tool()
    commit = _fixture_sources(tmp_path, tool)
    staging, manifest_path = _paths(tmp_path)
    manifest = tool.prepare_gallery(
        root=tmp_path,
        staging_dir=staging,
        manifest_path=manifest_path,
        source_commit=commit,
    )
    manifest["notebooks"][0]["sha256"] = "0" * 64
    manifest_path.write_text(json.dumps(manifest), encoding="utf-8")

    with pytest.raises(ValueError, match="does not match the pinned Git snapshot"):
        tool.verify_local_bundle(root=tmp_path, manifest_path=manifest_path)


def test_manifest_boundary_cannot_be_relaxed(tmp_path: Path) -> None:
    tool = _tool()
    commit = _fixture_sources(tmp_path, tool)
    staging, manifest_path = _paths(tmp_path)
    manifest = tool.prepare_gallery(
        root=tmp_path,
        staging_dir=staging,
        manifest_path=manifest_path,
        source_commit=commit,
    )
    manifest["state"] = "published"
    manifest_path.write_text(json.dumps(manifest), encoding="utf-8")

    with pytest.raises(ValueError, match="manifest identity is invalid"):
        tool.verify_local_bundle(root=tmp_path, manifest_path=manifest_path)


def test_planned_destination_is_fixed_before_external_upload(tmp_path: Path) -> None:
    tool = _tool()
    commit = _fixture_sources(tmp_path, tool)
    staging, manifest_path = _paths(tmp_path)
    manifest = tool.prepare_gallery(
        root=tmp_path,
        staging_dir=staging,
        manifest_path=manifest_path,
        source_commit=commit,
    )
    manifest["planned_destination"]["service"] = "somewhere-else"
    manifest_path.write_text(json.dumps(manifest), encoding="utf-8")

    with pytest.raises(ValueError, match="planned destination is invalid"):
        tool.verify_local_bundle(root=tmp_path, manifest_path=manifest_path)


def test_static_previews_are_exactly_nine_and_deterministic(tmp_path: Path) -> None:
    tool = _tool()
    commit = _fixture_sources(tmp_path, tool, preview_pngs=True)
    staging, manifest_path = _paths(tmp_path)
    tool.prepare_gallery(
        root=tmp_path,
        staging_dir=staging,
        manifest_path=manifest_path,
        source_commit=commit,
    )
    preview_dir = staging / "static-preview"
    first = tool.prepare_static_previews(
        root=tmp_path, manifest_path=manifest_path, output_dir=preview_dir
    )
    first_files = {
        item["rst"]: (preview_dir / item["rst"]).read_bytes()
        for item in first["views"]
    }
    second = tool.prepare_static_previews(
        root=tmp_path, manifest_path=manifest_path, output_dir=preview_dir
    )

    assert first == second
    assert len(second["views"]) == 9
    assert all(
        (preview_dir / path).read_bytes() == data for path, data in first_files.items()
    )
    assert tool.verify_static_previews(
        root=tmp_path,
        manifest_path=manifest_path,
        preview_dir=preview_dir,
    ) == second

    (preview_dir / second["views"][0]["image"]).write_bytes(
        (preview_dir / second["views"][1]["image"]).read_bytes()
    )
    with pytest.raises(ValueError, match="differs from pinned output"):
        tool.verify_static_previews(
            root=tmp_path,
            manifest_path=manifest_path,
            preview_dir=preview_dir,
        )

    second = tool.prepare_static_previews(
        root=tmp_path, manifest_path=manifest_path, output_dir=preview_dir
    )
    (preview_dir / second["views"][-1]["rst"]).unlink()
    with pytest.raises(ValueError, match="exact 18 files"):
        tool.verify_static_previews(
            root=tmp_path,
            manifest_path=manifest_path,
            preview_dir=preview_dir,
        )


def test_repository_is_still_in_local_prepared_phase() -> None:
    tool = _tool()
    manifest = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    ignore = (ROOT / ".gitignore").read_text(encoding="utf-8")

    assert "/release/0.1.0rc1/gallery-staging/" in ignore
    assert manifest["state"] == "local_prepared_external_preservation_pending"
    inventory, _contents = tool.snapshot_source_inventory(
        ROOT, manifest["source_commit"], require_worktree=False
    )
    assert manifest["notebooks"] == inventory
    tool.snapshot_source_inventory(ROOT, manifest["source_commit"])
