from __future__ import annotations

import hashlib
import json
from pathlib import Path
import subprocess
import sys


ROOT = Path(__file__).resolve().parents[1]
EXPORTER = ROOT / "tools" / "export_clean_repository.py"


def _write(root: Path, path: str, content: str = "fixture\n") -> None:
    target = root / path
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text(content, encoding="utf-8")


def _commit(root: Path) -> str:
    subprocess.run(["git", "init", "-q"], cwd=root, check=True)
    subprocess.run(["git", "add", "."], cwd=root, check=True)
    subprocess.run(
        [
            "git",
            "-c",
            "user.name=Export Test",
            "-c",
            "user.email=export@example.invalid",
            "commit",
            "-qm",
            "source fixture",
        ],
        cwd=root,
        check=True,
    )
    return subprocess.run(
        ["git", "rev-parse", "HEAD"],
        cwd=root,
        text=True,
        capture_output=True,
        check=True,
    ).stdout.strip()


def _source_fixture(root: Path) -> str:
    included = {
        ".github/workflows/ci.yml",
        ".gitignore",
        ".readthedocs.yaml",
        "LICENSE",
        "MANIFEST.in",
        "README.md",
        "application_sc_SVC_recon.py",
        "application_sc_SVC_recon.sh",
        "application_sp_SVC_recon.py",
        "application_sp_SVC_recon.sh",
        "benchmark_launcher.py",
        "benchmark_main.py",
        "benchmark_main.sh",
        "constraints/python-3.11.txt",
        "docs/Makefile",
        "docs/conf.py",
        "docs/index.rst",
        "docs/requirements.txt",
        "docs/source/quickstart.rst",
        "png/revise-svc.svg",
        "pyproject.toml",
        "reconstruct.py",
        "release/0.1.0rc1/gate-report.schema.json",
        "revise/__init__.py",
        "revise/revise.yaml",
        "scripts/build_histology_priors.py",
        "tests/test_cli_contract.py",
        "tools/build_release_artifacts.py",
    }
    excluded = {
        "application_sc_SVC_analysis_case.ipynb",
        "benchmark_identity_free_ablation.py",
        "docs/plans/internal.md",
        "docs/superpowers/specs/internal.md",
        "logo/REVISE.png",
        "release/0.1.0rc1/gallery-manifest.source.json",
        "release/0.1.0rc1/status.json",
        "release/legacy/legacy-release-index.json",
        "reproduce/case/example.ipynb",
        "tests/test_gallery_contract.py",
        "tests/test_legacy_release_index.py",
        "tests/test_release_state.py",
        "tools/check_release_state.py",
        "tools/gallery_bundle.py",
    }
    for path in sorted(included | excluded):
        _write(root, path, f"content for {path}\n")
    _write(
        root,
        "release/clean-export-allowlist.txt",
        "\n".join(sorted(included)) + "\n",
    )
    docs_link = root / "docs/case/example.ipynb"
    docs_link.parent.mkdir(parents=True, exist_ok=True)
    docs_link.symlink_to("../../reproduce/case/example.ipynb")
    return _commit(root)


def _run_export(source: Path, commit: str, output: Path) -> subprocess.CompletedProcess:
    return subprocess.run(
        [
            sys.executable,
            EXPORTER,
            "--source-root",
            source,
            "--source-commit",
            commit,
            "--output",
            output,
            "--legacy-name",
            "REVISE-legacy",
            "--legacy-remote",
            "https://github.com/wuys13/REVISE-legacy",
        ],
        cwd=ROOT,
        text=True,
        capture_output=True,
        check=False,
    )


def _verify_export(
    source: Path, commit: str, output: Path
) -> subprocess.CompletedProcess:
    return subprocess.run(
        [
            sys.executable,
            EXPORTER,
            "--source-root",
            source,
            "--source-commit",
            commit,
            "--verify-output",
            output,
            "--legacy-name",
            "REVISE-legacy",
            "--legacy-remote",
            "https://github.com/wuys13/REVISE-legacy",
        ],
        cwd=ROOT,
        text=True,
        capture_output=True,
        check=False,
    )


def test_export_keeps_product_tree_and_indexes_every_excluded_asset(
    tmp_path: Path,
) -> None:
    source = tmp_path / "source"
    source.mkdir()
    commit = _source_fixture(source)
    output = tmp_path / "clean"

    result = _run_export(source, commit, output)

    assert result.returncode == 0, result.stderr
    verification = _verify_export(source, commit, output)
    assert verification.returncode == 0, verification.stderr
    assert (output / "revise/__init__.py").is_file()
    assert (output / "benchmark_main.py").is_file()
    assert (output / "png/revise-svc.svg").is_file()
    assert (output / "MIGRATION.md").is_file()
    assert not (output / "reproduce").exists()
    assert not (output / "docs/plans").exists()
    assert not (output / "application_sc_SVC_analysis_case.ipynb").exists()

    index = json.loads((output / "legacy-assets.json").read_text(encoding="utf-8"))
    assert index["source"] == {
        "commit": commit,
        "repository": "https://github.com/wuys13/REVISE-legacy",
        "repository_name": "REVISE-legacy",
    }
    indexed = {item["path"]: item for item in index["excluded_assets"]}
    expected = (source / "reproduce/case/example.ipynb").read_bytes()
    assert indexed["reproduce/case/example.ipynb"]["sha256"] == hashlib.sha256(
        expected
    ).hexdigest()
    assert indexed["docs/case/example.ipynb"]["kind"] == "symlink"
    assert all(item["reason"] for item in indexed.values())
    assert all(item["retrieval"] for item in indexed.values())
    assert "zenodo" not in json.dumps(index).lower()
    assert "zenodo" not in (output / "MIGRATION.md").read_text().lower()


def test_source_verification_rejects_an_incomplete_legacy_asset_index(
    tmp_path: Path,
) -> None:
    source = tmp_path / "source"
    source.mkdir()
    commit = _source_fixture(source)
    output = tmp_path / "clean"
    assert _run_export(source, commit, output).returncode == 0
    index_path = output / "legacy-assets.json"
    index = json.loads(index_path.read_text(encoding="utf-8"))
    index["excluded_assets"].pop()
    index_path.write_text(json.dumps(index), encoding="utf-8")

    result = _verify_export(source, commit, output)

    assert result.returncode != 0
    assert "legacy asset index does not match source commit" in result.stderr


def test_source_verification_rejects_a_modified_retained_file(
    tmp_path: Path,
) -> None:
    source = tmp_path / "source"
    source.mkdir()
    commit = _source_fixture(source)
    output = tmp_path / "clean"
    assert _run_export(source, commit, output).returncode == 0
    (output / "README.md").write_text("modified\n", encoding="utf-8")

    result = _verify_export(source, commit, output)

    assert result.returncode != 0
    assert "clean export does not match source commit" in result.stderr


def test_export_fails_closed_on_an_unclassified_tracked_path(tmp_path: Path) -> None:
    source = tmp_path / "source"
    source.mkdir()
    _write(source, "README.md")
    _write(source, "release/clean-export-allowlist.txt", "README.md\n")
    _write(source, "notes.txt")
    commit = _commit(source)

    result = _run_export(source, commit, tmp_path / "clean")

    assert result.returncode != 0
    assert "unclassified tracked path: notes.txt" in result.stderr


def test_export_fails_closed_inside_an_approved_product_directory(
    tmp_path: Path,
) -> None:
    source = tmp_path / "source"
    source.mkdir()
    commit = _source_fixture(source)
    _write(source, "revise/internal-ledger.json")
    commit = _commit(source)

    result = _run_export(source, commit, tmp_path / "clean")

    assert result.returncode != 0
    assert "unclassified tracked path: revise/internal-ledger.json" in result.stderr


def test_export_rejects_a_symlink_inside_the_product_package(tmp_path: Path) -> None:
    source = tmp_path / "source"
    source.mkdir()
    _write(source, "README.md")
    package = source / "revise"
    package.mkdir()
    (package / "escape.py").symlink_to("../README.md")
    _write(
        source,
        "release/clean-export-allowlist.txt",
        "README.md\nrevise/escape.py\n",
    )
    commit = _commit(source)

    result = _run_export(source, commit, tmp_path / "clean")

    assert result.returncode != 0
    assert "included paths must be regular files" in result.stderr
    assert not (tmp_path / "clean").exists()


def test_export_excludes_notebooks_even_when_allowlisted_with_uppercase_suffix(
    tmp_path: Path,
) -> None:
    source = tmp_path / "source"
    source.mkdir()
    commit = _source_fixture(source)
    notebook = "docs/source/HISTORICAL.IPYNB"
    _write(source, notebook)
    allowlist = source / "release/clean-export-allowlist.txt"
    paths = allowlist.read_text(encoding="utf-8").splitlines()
    allowlist.write_text("\n".join(sorted([*paths, notebook])) + "\n")
    commit = _commit(source)
    output = tmp_path / "clean"

    result = _run_export(source, commit, output)

    assert result.returncode == 0, result.stderr
    assert not (output / notebook).exists()
    index = json.loads((output / "legacy-assets.json").read_text())
    assert notebook in {item["path"] for item in index["excluded_assets"]}


def test_active_source_contract_uses_legacy_index_instead_of_external_gallery() -> None:
    plan = ROOT / "docs/plans/2026-07-21-002-clean-repository-export-plan.md"
    deprecated = [
        ROOT / "release/0.1.0rc1/gallery-manifest.source.json",
        ROOT / "tools/gallery_bundle.py",
        ROOT / "tests/test_gallery_contract.py",
    ]
    assert plan.is_file()
    assert all(not path.exists() for path in deprecated)
    assert "/release/0.1.0rc1/gallery-staging/" not in (
        ROOT / ".gitignore"
    ).read_text(encoding="utf-8")
    plan_text = plan.read_text(encoding="utf-8")
    assert "REVISE-legacy" in plan_text
    assert "legacy-assets.json" in plan_text
    assert "do not modify notebook bytes" in plan_text

    status = json.loads(
        (ROOT / "release/0.1.0rc1/status.json").read_text(encoding="utf-8")
    )
    units = {unit["id"]: unit for unit in status["units"]}
    assert units["U18"]["state"] == "verified"
    assert units["U18"]["blocker_reason"] is None
    assert units["U19"]["state"] == "verified"
    assert units["U19"]["depends_on"] == ["U17", "U18"]
    assert units["U19"]["evidence"] == [
        {
            "kind": "git",
            "value": "5192704d8b5d01e5e0eab5908db05af4e757847c",
        },
        {"kind": "repo", "value": "SUCCESSOR.md"},
    ]

    public_migration_text = "\n".join(
        [
            (ROOT / "README.md").read_text(encoding="utf-8"),
            (ROOT / "docs/source/gallery.rst").read_text(encoding="utf-8"),
        ]
    ).lower()
    assert "zenodo" not in public_migration_text


def test_current_legacy_repository_is_not_a_clean_export() -> None:
    checker = ROOT / "tools/check_repository.py"
    result = subprocess.run(
        [sys.executable, checker, "--root", ROOT],
        cwd=ROOT,
        text=True,
        capture_output=True,
        check=False,
    )

    assert result.returncode != 0
    assert "clean repository must have exactly one commit" in result.stderr
