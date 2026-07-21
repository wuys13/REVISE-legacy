#!/usr/bin/env python3
"""Export the clean REVISE product tree from one legacy Git commit."""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import stat
import subprocess
import sys
import tempfile
from pathlib import Path, PurePosixPath


ALLOWLIST_PATH = "release/clean-export-allowlist.txt"
INCLUDE_ROOT_FILES = {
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
    "pyproject.toml",
    "reconstruct.py",
}
EXCLUDE_ROOT_FILES = {
    "SUCCESSOR.md": (
        "migration_record",
        "The successor pointer belongs only to the renamed legacy repository.",
    ),
    "application_sc_SVC_analysis_case.ipynb": (
        "historical_notebook",
        "Executed research notebook retained with the legacy repository.",
    ),
    "benchmark_identity_free_ablation.py": (
        "research_experiment",
        "Standalone research ablation is not part of the supported product interface.",
    ),
}
EXCLUDE_TESTS = {
    "tests/test_gallery_contract.py": "Retired external-gallery migration contract.",
    "tests/test_legacy_release_index.py": "Legacy live-state evidence contract.",
    "tests/test_release_state.py": "Internal implementation-ledger contract.",
    "tests/test_repository_export.py": (
        "One-time source-export contract retained in the legacy repository."
    ),
}
INCLUDE_TOOLS = {
    "tools/build_release_artifacts.py",
    "tools/check_repository.py",
    "tools/create_ci_gate_reports.py",
    "tools/create_release_manifest.py",
    "tools/release_manifest.py",
}
EXCLUDE_TOOLS = {
    "tools/check_release_state.py": "Internal implementation-ledger validator.",
    "tools/export_clean_repository.py": (
        "One-time exporter retained in the legacy repository."
    ),
    "tools/gallery_bundle.py": "Retired external-gallery migration tool.",
}
INCLUDE_RELEASE = {
    "release/0.1.0rc1/gate-report.schema.json",
    "release/0.1.0rc1/release-manifest.schema.json",
    "release/0.1.0rc1/release-manifest.template.json",
}


def _excluded(path: str) -> tuple[str, str] | None:
    if path.casefold().endswith(".ipynb"):
        return (
            "historical_notebook",
            "Notebook retained with the legacy repository.",
        )
    if path in EXCLUDE_ROOT_FILES:
        return EXCLUDE_ROOT_FILES[path]
    if path in EXCLUDE_TESTS:
        return "legacy_test", EXCLUDE_TESTS[path]
    if path.startswith("docs/plans/") or path.startswith("docs/superpowers/"):
        return (
            "implementation_history",
            "Internal implementation plan retained with the legacy repository.",
        )
    if path.startswith("docs/benchmark/") or path.startswith("docs/case/"):
        return (
            "historical_notebook_link",
            "Documentation symlink points to a notebook retained in the legacy "
            "repository.",
        )
    if path.startswith("reproduce/"):
        return (
            "research_reproduction",
            "Research reproduction asset retained with the legacy repository.",
        )
    if path.startswith("logo/") or (
        path.startswith("png/") and path != "png/revise-svc.svg"
    ):
        return (
            "historical_figure",
            "Large or unused historical figure retained with the legacy repository.",
        )
    if path.startswith("release/legacy/"):
        return (
            "legacy_release_evidence",
            "Observed legacy release evidence remains with the legacy repository.",
        )
    if path in {
        ALLOWLIST_PATH,
        "release/0.1.0rc1/gallery-manifest.source.json",
        "release/0.1.0rc1/status.json",
    }:
        return (
            "implementation_ledger",
            "Internal migration coordination state is not a product contract.",
        )
    if path in EXCLUDE_TOOLS:
        return "migration_tool", EXCLUDE_TOOLS[path]
    return None


def _include_metadata(path: str) -> tuple[str, str]:
    if path in INCLUDE_ROOT_FILES:
        return "product_root", "Supported product or compatibility interface."
    if path.startswith(".github/workflows/"):
        return "automation", "Current CI or release automation."
    if path.startswith("constraints/"):
        return "release_constraints", "Tested release constraint set."
    if path.startswith("revise/"):
        return "runtime", "Installed REVISE package implementation."
    if path.startswith("scripts/"):
        return "supported_script", "Supported optional product helper."
    if path.startswith("tests/"):
        return "test", "Regression coverage for the retained product tree."
    if path.startswith("docs/source/") or path in {
        "docs/Makefile",
        "docs/conf.py",
        "docs/index.rst",
        "docs/make.bat",
        "docs/requirements.txt",
    }:
        return "documentation", "Current public product documentation."
    if path == "png/revise-svc.svg":
        return "brand_asset", "Lightweight product overview asset."
    if path in INCLUDE_RELEASE:
        return "release_contract", "Current detached release contract."
    if path in INCLUDE_TOOLS:
        return "release_tool", "Current build or release verification tool."
    raise ValueError(f"allowlisted path has no approved product role: {path}")


def classify_path(path: str, allowlist: set[str]) -> tuple[str, str, str]:
    exclusion = _excluded(path)
    if exclusion:
        category, reason = exclusion
        return "exclude", category, reason
    if path not in allowlist:
        raise ValueError(f"unclassified tracked path: {path}")
    category, reason = _include_metadata(path)
    return "include", category, reason


def _git(root: Path, *args: str, text: bool = False):
    result = subprocess.run(
        ["git", *args],
        cwd=root,
        capture_output=True,
        text=text,
        check=False,
    )
    if result.returncode:
        message = result.stderr.strip() if text else result.stderr.decode().strip()
        raise ValueError(message or f"Git command failed: {' '.join(args)}")
    return result.stdout


def _resolve_commit(root: Path, value: str) -> str:
    commit = _git(root, "rev-parse", f"{value}^{{commit}}", text=True).strip()
    if not re.fullmatch(r"[0-9a-f]{40}", commit):
        raise ValueError("source commit must resolve to a full Git SHA")
    return commit


def _tree(root: Path, commit: str) -> list[tuple[str, str, str]]:
    raw = _git(root, "ls-tree", "-r", "-z", commit)
    entries = []
    for record in raw.split(b"\0"):
        if not record:
            continue
        header, separator, raw_path = record.partition(b"\t")
        if not separator:
            raise ValueError("invalid Git tree record")
        mode, object_type, object_id = header.decode("ascii").split()
        if object_type != "blob":
            raise ValueError(f"unsupported Git object type at {raw_path!r}")
        path = raw_path.decode("utf-8")
        pure = PurePosixPath(path)
        if pure.is_absolute() or pure.as_posix() != path or ".." in pure.parts:
            raise ValueError(f"unsafe tracked path: {path}")
        entries.append((path, mode, object_id))
    return entries


def _blob(root: Path, object_id: str) -> bytes:
    return _git(root, "cat-file", "blob", object_id)


def _load_allowlist(
    root: Path, entries: list[tuple[str, str, str]]
) -> set[str]:
    matches = [entry for entry in entries if entry[0] == ALLOWLIST_PATH]
    if len(matches) != 1 or matches[0][1] != "100644":
        raise ValueError("clean export allowlist is missing or invalid")
    try:
        raw = _blob(root, matches[0][2]).decode("utf-8")
    except UnicodeDecodeError as exc:
        raise ValueError("clean export allowlist is not UTF-8") from exc
    paths = raw.splitlines()
    if not raw.endswith("\n") or paths != sorted(set(paths)) or not all(paths):
        raise ValueError("clean export allowlist must be sorted and unique")
    tree_paths = {path for path, _mode, _object_id in entries}
    missing = set(paths) - tree_paths
    if missing:
        raise ValueError(f"allowlisted path is missing: {sorted(missing)[0]}")
    return set(paths)


def _migration_markdown(name: str, remote: str, commit: str) -> str:
    return f"""# Migration provenance

This repository is a selective, unrelated-history export of `{name}`.

- Legacy repository: `{remote}`
- Exact source commit: `{commit}`
- Export model: product code, supported interfaces, tests, documentation, and
  release contracts only
- Historical assets: see `legacy-assets.json`

The legacy Git history was intentionally not imported. Research notebooks,
stored outputs, implementation plans, and legacy release observations remain
available from the exact source commit and paths recorded in the asset index.
"""


def _validate_legacy_identity(name: str, remote: str) -> None:
    if name != "REVISE-legacy":
        raise ValueError("legacy repository name must be REVISE-legacy")
    if not re.fullmatch(
        r"https://github\.com/[^/]+/REVISE-legacy(?:\.git)?", remote
    ):
        raise ValueError("legacy repository locator must name REVISE-legacy")


def _export_plan(
    root: Path, commit: str
) -> list[tuple[str, str, bytes, str, str, str]]:
    entries = _tree(root, commit)
    allowlist = _load_allowlist(root, entries)
    plan = []
    for path, mode, object_id in entries:
        action, category, reason = classify_path(path, allowlist)
        if action == "include" and mode not in {"100644", "100755"}:
            raise ValueError(f"included paths must be regular files: {path}")
        if action == "exclude" and mode not in {"100644", "100755", "120000"}:
            raise ValueError(f"unsupported excluded Git mode {mode}: {path}")
        plan.append((path, mode, _blob(root, object_id), action, category, reason))
    return plan


def _expected_export(
    *,
    source_root: Path,
    commit: str,
    legacy_name: str,
    legacy_remote: str,
) -> tuple[dict[str, tuple[str, bytes]], dict]:
    _validate_legacy_identity(legacy_name, legacy_remote)
    files = {}
    excluded = []
    for path, mode, content, action, category, reason in _export_plan(
        source_root, commit
    ):
        if action == "include":
            files[path] = (mode, content)
            continue
        excluded.append(
            {
                "path": path,
                "kind": "symlink" if mode == "120000" else "file",
                "category": category,
                "size": len(content),
                "sha256": hashlib.sha256(content).hexdigest(),
                "reason": reason,
                "retrieval": f"git -C {legacy_name} show {commit}:{path}",
            }
        )
    index = {
        "schema_version": 1,
        "source": {
            "repository_name": legacy_name,
            "repository": legacy_remote,
            "commit": commit,
        },
        "excluded_assets": excluded,
    }
    files["legacy-assets.json"] = (
        "100644",
        (json.dumps(index, indent=2, sort_keys=True) + "\n").encode(),
    )
    files["MIGRATION.md"] = (
        "100644",
        _migration_markdown(legacy_name, legacy_remote, commit).encode(),
    )
    return files, index


def verify_export(
    *,
    source_root: Path,
    source_commit: str,
    output: Path,
    legacy_name: str,
    legacy_remote: str,
) -> None:
    commit = _resolve_commit(source_root, source_commit)
    expected, expected_index = _expected_export(
        source_root=source_root,
        commit=commit,
        legacy_name=legacy_name,
        legacy_remote=legacy_remote,
    )
    actual_paths = {
        path.relative_to(output).as_posix()
        for path in output.rglob("*")
        if path.is_symlink() or not path.is_dir()
    }
    if actual_paths != set(expected):
        raise ValueError("clean export does not match source commit")
    for path, (mode, content) in expected.items():
        actual = output / path
        metadata = actual.lstat()
        if actual.is_symlink() or not stat.S_ISREG(metadata.st_mode):
            raise ValueError("clean export does not match source commit")
        executable = bool(metadata.st_mode & stat.S_IXUSR)
        if executable != (mode == "100755") or actual.read_bytes() != content:
            if path == "legacy-assets.json":
                raise ValueError("legacy asset index does not match source commit")
            raise ValueError("clean export does not match source commit")
    actual_index = json.loads((output / "legacy-assets.json").read_text())
    if actual_index != expected_index:
        raise ValueError("legacy asset index does not match source commit")


def export_repository(
    *,
    source_root: Path,
    source_commit: str,
    output: Path,
    legacy_name: str,
    legacy_remote: str,
) -> dict:
    source_root = source_root.resolve()
    output = output.resolve()
    if output.exists():
        raise ValueError("clean export output must not already exist")
    commit = _resolve_commit(source_root, source_commit)
    files, index = _expected_export(
        source_root=source_root,
        commit=commit,
        legacy_name=legacy_name,
        legacy_remote=legacy_remote,
    )
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(
        prefix=f".{output.name}.", dir=output.parent
    ) as temporary:
        staged = Path(temporary) / output.name
        staged.mkdir()
        for path, (mode, content) in files.items():
            destination = staged / path
            destination.parent.mkdir(parents=True, exist_ok=True)
            destination.write_bytes(content)
            os.chmod(destination, 0o755 if mode == "100755" else 0o644)
        os.replace(staged, output)
    return index


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--source-root", required=True, type=Path)
    parser.add_argument("--source-commit", required=True)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--verify-output", type=Path)
    parser.add_argument("--legacy-name")
    parser.add_argument("--legacy-remote")
    parser.add_argument("--check-source", action="store_true")
    args = parser.parse_args()
    try:
        commit = _resolve_commit(args.source_root, args.source_commit)
        if args.check_source:
            plan = _export_plan(args.source_root, commit)
            print(f"classified {len(plan)} tracked paths at {commit}")
            return 0
        if not args.legacy_name or not args.legacy_remote:
            parser.error(
                "export verification requires --legacy-name and --legacy-remote"
            )
        if args.verify_output:
            verify_export(
                source_root=args.source_root,
                source_commit=commit,
                output=args.verify_output,
                legacy_name=args.legacy_name,
                legacy_remote=args.legacy_remote,
            )
            print(f"verified clean export against {commit}")
            return 0
        if not args.output:
            parser.error("export requires --output")
        index = export_repository(
            source_root=args.source_root,
            source_commit=commit,
            output=args.output,
            legacy_name=args.legacy_name,
            legacy_remote=args.legacy_remote,
        )
    except (OSError, ValueError, json.JSONDecodeError) as exc:
        print(str(exc), file=sys.stderr)
        return 1
    count = len(index["excluded_assets"])
    print(f"exported clean tree with {count} indexed legacy assets")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
