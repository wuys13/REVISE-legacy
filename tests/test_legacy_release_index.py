from __future__ import annotations

import hashlib
import json
import re
from pathlib import Path


REPO_ROOT = Path(__file__).resolve().parents[1]
INDEX_PATH = REPO_ROOT / "release/legacy/legacy-release-index.json"
EVIDENCE_ROOT = REPO_ROOT / "release/legacy/evidence"
REPOSITORY_PARENT = REPO_ROOT.parent
EXPECTED_SERVICES = {"github", "pypi", "readthedocs", "zenodo"}
EXPECTED_RESPONSE_COUNT = 10
EXPECTED_RESPONSE_LOCATORS = {
    "release/legacy/evidence/github/repository.json",
    "release/legacy/evidence/github/branch-sl.json",
    "release/legacy/evidence/github/releases.json",
    "release/legacy/evidence/github/tags.json",
    "release/legacy/evidence/pypi/project.json",
    "release/legacy/evidence/readthedocs/project-v3.json",
    "release/legacy/evidence/readthedocs/versions-v3.json",
    "release/legacy/evidence/readthedocs/builds-v3.json",
    "release/legacy/evidence/zenodo/record-17607778.json",
    "release/legacy/evidence/zenodo/record-17705737.json",
}
ARTIFACT_FIELDS = {
    "filename",
    "url",
    "size",
    "sha256",
    "publish_time",
    "source",
    "evidence_locator",
}


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _safe_relative_path(locator: str) -> Path:
    path = Path(locator)
    assert not path.is_absolute(), f"evidence locator must be relative: {locator}"
    assert ".." not in path.parts, f"evidence locator contains '..': {locator}"
    assert path.as_posix() == locator, f"evidence locator must be POSIX: {locator}"
    return path


def _pypi_normalized_artifacts(project: dict, source: str) -> list[dict]:
    normalized = []
    for version, files in project["releases"].items():
        for file_info in files:
            normalized.append(
                {
                    "version": version,
                    "filename": file_info["filename"],
                    "url": file_info["url"],
                    "size": file_info["size"],
                    "sha256": file_info["digests"]["sha256"],
                    "publish_time": file_info["upload_time_iso_8601"],
                    "source": source,
                    "package_type": file_info["packagetype"],
                    "python_version": file_info["python_version"],
                    "yanked": file_info["yanked"],
                }
            )
    return sorted(normalized, key=lambda item: (item["version"], item["filename"]))


def test_legacy_release_index_structure_and_optional_local_evidence() -> None:
    assert INDEX_PATH.is_file(), "legacy release index has not been frozen"

    raw = INDEX_PATH.read_text(encoding="utf-8")
    index = json.loads(raw)
    assert index["schema_version"] == 1
    assert index["record_role"] == "observed_legacy_lineage"
    assert set(index["services"]) == EXPECTED_SERVICES
    assert len(raw.encode("utf-8")) < 256_000
    assert not re.search(
        r'(?i)"(?:access[_-]?token|authorization|password|private[_-]?key|secret)"\s*:',
        raw,
    )
    for forbidden in (
        '"raw_body"',
        '"body_base64"',
        '"raw_response"',
        '"response_body"',
        '"headers"',
        '"cookie"',
        "bearer ",
        "-----begin private key-----",
    ):
        assert forbidden not in raw.lower()

    proof_boundary = index["proof_boundary"]
    assert any(
        "tracked index alone cannot prove historical bytes or normalization completeness"
        in statement
        for statement in proof_boundary["does_not_confirm"]
    )
    assert any(
        "when present" in statement.lower()
        and "68 PyPI sdist/Wheel files" in statement
        for statement in proof_boundary["confirms"]
    )

    bundle = index["external_evidence_bundle"]
    assert bundle["role"] == "content_addressed_evidence_bundle"
    assert bundle["locator_base"] == "repository_parent"
    bundle_locator = _safe_relative_path(bundle["locator"])
    assert bundle["size"] >= 0
    assert re.fullmatch(r"[0-9a-f]{64}", bundle["sha256"])
    assert bundle["readback"] == "verify_if_present"
    bundle_path = REPOSITORY_PARENT / bundle_locator
    assert bundle_path.resolve().is_relative_to(REPOSITORY_PARENT.resolve())
    assert not bundle_path.resolve().is_relative_to(REPO_ROOT.resolve())
    if bundle_path.is_file():
        assert bundle_path.stat().st_size == bundle["size"]
        assert _sha256(bundle_path) == bundle["sha256"]

    evidence_available = EVIDENCE_ROOT.is_dir()
    available_artifacts = []
    response_count = 0
    response_locators = []
    for service_name, service in index["services"].items():
        assert service["status"] in {"available", "partial", "unresolved"}
        assert isinstance(service["source"], str) and service["source"].startswith(
            "https://"
        )
        assert isinstance(service.get("unresolved", []), list)

        for evidence in service.get("evidence", []):
            response_count += 1
            response_locators.append(evidence["locator"])
            assert {"locator", "size", "sha256", "source"} <= set(evidence)
            assert evidence["size"] >= 0
            assert re.fullmatch(r"[0-9a-f]{64}", evidence["sha256"])
            locator = REPO_ROOT / _safe_relative_path(evidence["locator"])
            assert locator.resolve().is_relative_to(EVIDENCE_ROOT.resolve())
            if evidence_available:
                assert locator.is_file(), (
                    f"missing local response evidence for {service_name}: {locator}"
                )
                assert locator.stat().st_size == evidence["size"]
                assert _sha256(locator) == evidence["sha256"]

        for artifact in service.get("artifacts", []):
            available_artifacts.append((service_name, artifact))
            assert ARTIFACT_FIELDS <= set(artifact)
            assert artifact["size"] >= 0
            assert re.fullmatch(r"[0-9a-f]{64}", artifact["sha256"])
            assert isinstance(artifact["publish_time"], str)
            assert artifact["source"].startswith("https://")

            locator = REPO_ROOT / _safe_relative_path(
                artifact["evidence_locator"]
            )
            assert locator.resolve().is_relative_to(EVIDENCE_ROOT.resolve())
            if evidence_available:
                assert locator.is_file(), (
                    f"missing local evidence for {service_name}: {locator}"
                )
                assert locator.stat().st_size == artifact["size"]
                assert _sha256(locator) == artifact["sha256"]

    assert response_count == EXPECTED_RESPONSE_COUNT
    assert len(response_locators) == len(set(response_locators))
    assert set(response_locators) == EXPECTED_RESPONSE_LOCATORS
    assert available_artifacts, "no available legacy release artifacts were indexed"

    pypi_artifacts = index["services"]["pypi"]["artifacts"]
    assert len(pypi_artifacts) == 68
    assert len({artifact["filename"] for artifact in pypi_artifacts}) == 68
    assert len({artifact["evidence_locator"] for artifact in pypi_artifacts}) == 68

    zenodo_unresolved = index["services"]["zenodo"]["unresolved"]
    assert zenodo_unresolved
    assert {
        item["fact"] for item in zenodo_unresolved
    } == {"zenodo_file_bytes_and_sha256_validation"}
    assert all(
        item["deferred_until"] == "after_non_data_gates_and_owner_confirmation"
        for item in zenodo_unresolved
    )

    if evidence_available:
        pypi_service = index["services"]["pypi"]
        project_path = EVIDENCE_ROOT / "pypi/project.json"
        project_evidence = next(
            item
            for item in pypi_service["evidence"]
            if item["locator"] == "release/legacy/evidence/pypi/project.json"
        )
        assert _sha256(project_path) == project_evidence["sha256"]
        project = json.loads(project_path.read_text(encoding="utf-8"))
        expected = _pypi_normalized_artifacts(project, pypi_service["source"])
        actual = sorted(
            [
                {
                    key: artifact[key]
                    for key in (
                        "version",
                        "filename",
                        "url",
                        "size",
                        "sha256",
                        "publish_time",
                        "source",
                        "package_type",
                        "python_version",
                        "yanked",
                    )
                }
                for artifact in pypi_service["artifacts"]
            ],
            key=lambda item: (item["version"], item["filename"]),
        )
        assert actual == expected
        assert {
            path.name for path in (EVIDENCE_ROOT / "artifacts").iterdir()
            if path.is_file()
        } == {artifact["filename"] for artifact in pypi_service["artifacts"]}
