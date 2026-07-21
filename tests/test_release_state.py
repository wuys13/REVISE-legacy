from __future__ import annotations

import copy
import importlib.util
import json
import subprocess
import sys
from collections import Counter
from pathlib import Path

import pytest


REPO_ROOT = Path(__file__).resolve().parents[1]
CHECKER_PATH = REPO_ROOT / "tools" / "check_release_state.py"
STATE_PATH = REPO_ROOT / "release" / "0.1.0rc1" / "status.json"


def _checker():
    assert CHECKER_PATH.is_file(), f"missing release-state checker: {CHECKER_PATH}"
    spec = importlib.util.spec_from_file_location("check_release_state", CHECKER_PATH)
    assert spec and spec.loader
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _valid_state() -> dict:
    assert STATE_PATH.is_file(), f"missing release-state ledger: {STATE_PATH}"
    return json.loads(STATE_PATH.read_text(encoding="utf-8"))


def _errors(state: dict) -> list[str]:
    return _checker().validate_release_state(state)


def _unit(state: dict, unit_id: str) -> dict:
    return next(unit for unit in state["units"] if unit["id"] == unit_id)


def _audit(state: dict, audit_id: str) -> dict:
    return next(item for item in state["audit_dispositions"] if item["id"] == audit_id)


def _assert_error(state: dict, fragment: str) -> None:
    errors = _errors(state)
    assert any(fragment in error for error in errors), errors


def test_committed_release_state_is_valid() -> None:
    state = _valid_state()
    assert _errors(state) == []


def test_checker_constants_form_one_exact_audit_partition() -> None:
    checker = _checker()
    active_ids = [
        audit_id
        for audit_ids in checker.ACTIVE_ASSIGNMENTS.values()
        for audit_id in audit_ids
    ]
    all_ids = active_ids + list(checker.DEFERRED_AUDITS) + list(
        checker.CONTEXT_AUDITS
    ) + list(checker.HEALTHY_AUDITS) + list(checker.OUT_OF_SCOPE_AUDITS)
    counts = Counter(all_ids)

    assert set(checker.ACTIVE_ASSIGNMENTS) == set(checker.EXPECTED_GRAPH)
    assert set(all_ids) == checker.EXPECTED_AUDIT_IDS
    assert all(count == 1 for count in counts.values())
    assert set(checker.EXPECTED_AUDITS) == checker.EXPECTED_AUDIT_IDS
    assert len(checker.EXPECTED_AUDITS) == 66


def test_cli_accepts_default_and_explicit_state_path() -> None:
    for args in ([], [str(STATE_PATH)]):
        result = subprocess.run(
            [sys.executable, str(CHECKER_PATH), *args],
            cwd=REPO_ROOT,
            text=True,
            capture_output=True,
            check=False,
        )
        assert result.returncode == 0, result.stderr
        assert "valid release state: 0.1.0rc1" in result.stdout


def test_cli_returns_nonzero_for_invalid_state(tmp_path: Path) -> None:
    path = tmp_path / "invalid.json"
    path.write_text("{}", encoding="utf-8")
    result = subprocess.run(
        [sys.executable, str(CHECKER_PATH), str(path)],
        cwd=REPO_ROOT,
        text=True,
        capture_output=True,
        check=False,
    )
    assert result.returncode == 1
    assert "invalid release state" in result.stderr


def test_json_loader_rejects_duplicate_keys(tmp_path: Path) -> None:
    path = tmp_path / "duplicate.json"
    path.write_text('{"schema_version": 1, "schema_version": 1}', encoding="utf-8")
    with pytest.raises(ValueError, match="duplicate JSON key: schema_version"):
        _checker().load_json(path)


@pytest.mark.parametrize(
    ("mutation", "fragment"),
    [
        (lambda state: state["audit_dispositions"].append(copy.deepcopy(state["audit_dispositions"][0])), "duplicate audit IDs"),
        (lambda state: state["audit_dispositions"].pop(), "missing audit IDs"),
        (lambda state: state["audit_dispositions"].append({"id": "NOPE-01", "disposition": "context", "unit": None, "reason": "test", "related_id": None}), "unknown audit IDs"),
    ],
)
def test_audit_id_inventory_errors_are_explicit(mutation, fragment: str) -> None:
    state = _valid_state()
    mutation(state)
    _assert_error(state, fragment)


@pytest.mark.parametrize(
    ("mutation", "fragment"),
    [
        (lambda state: state["units"].append(copy.deepcopy(state["units"][0])), "duplicate unit IDs"),
        (lambda state: state["units"].pop(), "missing unit IDs"),
        (lambda state: state["units"].append({"id": "U99", "state": "pending", "depends_on": [], "owner": None, "evidence": [], "blocker_reason": None}), "unknown unit IDs"),
        (lambda state: _unit(state, "U3")["depends_on"].append("U99"), "unknown dependencies"),
        (lambda state: _unit(state, "U3")["depends_on"].append("U2"), "duplicate dependencies"),
        (lambda state: _unit(state, "U3")["depends_on"].remove("U2"), "dependency graph mismatch"),
    ],
)
def test_unit_inventory_and_dependency_errors_are_explicit(mutation, fragment: str) -> None:
    state = _valid_state()
    mutation(state)
    _assert_error(state, fragment)


def test_invalid_state_is_rejected() -> None:
    state = _valid_state()
    _unit(state, "U2")["state"] = "done"
    _assert_error(state, "invalid state")


@pytest.mark.parametrize(
    ("mutation", "fragment"),
    [
        (lambda state: _unit(state, "U2").update(state=[]), "invalid state"),
        (
            lambda state: _unit(state, "U1").update(
                evidence=[{"kind": [], "value": "proof"}]
            ),
            "invalid evidence kind",
        ),
        (lambda state: _audit(state, "ARCH-01").update(id=[]), "missing audit IDs"),
        (
            lambda state: _audit(state, "ARCH-01").update(related_id=[]),
            "unknown related_id",
        ),
        (
            lambda state: _audit(state, "ARCH-01").update(unit=[]),
            "must reference a known unit",
        ),
        (
            lambda state: _audit(state, "ARCH-01").update(disposition=[]),
            "invalid disposition",
        ),
    ],
)
def test_json_compatible_wrong_types_return_validation_errors(
    mutation, fragment: str
) -> None:
    state = _valid_state()
    mutation(state)
    _assert_error(state, fragment)


def test_at_most_one_unit_is_in_progress() -> None:
    state = _valid_state()
    for unit_id in ("U1", "U5"):
        unit = _unit(state, unit_id)
        unit["state"] = "in_progress"
        unit["owner"] = "root"
    _assert_error(state, "multiple in_progress units")


def test_active_unit_dependencies_must_be_verified() -> None:
    state = _valid_state()
    dependency = _unit(state, "U2")
    dependency["state"] = "pending"
    dependency["owner"] = None
    candidate = _unit(state, "U3")
    candidate["state"] = "in_progress"
    candidate["owner"] = "root"
    _assert_error(state, "U3 dependency U2 is not verified")


@pytest.mark.parametrize(
    ("mutation", "fragment"),
    [
        (lambda state: _unit(state, "U12").update(blocker_reason=None), "requires non-empty blocker_reason"),
        (lambda state: _unit(state, "U2").update(blocker_reason="not allowed"), "requires blocker_reason=null"),
        (lambda state: _unit(state, "U13").update(owner=None), "requires non-empty owner"),
        (lambda state: _unit(state, "U1").update(owner=""), "requires non-empty owner"),
        (lambda state: _unit(state, "U13").update(evidence=[]), "verified unit U13 requires evidence"),
        (lambda state: _unit(state, "U2").update(owner=7), "owner must be null or string"),
    ],
)
def test_unit_state_rules(mutation, fragment: str) -> None:
    state = _valid_state()
    mutation(state)
    _assert_error(state, fragment)


@pytest.mark.parametrize(
    ("audit_id", "unit", "fragment"),
    [
        ("QA-01", None, "active audit QA-01 must reference a known unit"),
        ("ARCH-03", "U1", "non-active audit ARCH-03 requires unit=null"),
    ],
)
def test_audit_disposition_unit_rules(audit_id: str, unit, fragment: str) -> None:
    state = _valid_state()
    _audit(state, audit_id)["unit"] = unit
    _assert_error(state, fragment)


@pytest.mark.parametrize(
    ("audit_id", "changes", "fragment"),
    [
        ("QA-01", {"unit": "U2"}, "audit mapping mismatch"),
        ("ARCH-03", {"disposition": "active", "unit": "U1"}, "audit mapping mismatch"),
        ("QA-01", {"disposition": "invalid"}, "invalid disposition"),
        ("QA-01", {"reason": ""}, "requires non-empty reason"),
        ("QA-01", {"related_id": "NOPE-01"}, "unknown related_id"),
    ],
)
def test_audit_mapping_and_field_rules(
    audit_id: str, changes: dict, fragment: str
) -> None:
    state = _valid_state()
    _audit(state, audit_id).update(changes)
    _assert_error(state, fragment)


@pytest.mark.parametrize(
    ("evidence", "fragment"),
    [
        ({"kind": "repo", "value": "/absolute/path"}, "invalid repo evidence"),
        ({"kind": "repo", "value": "docs/../secret"}, "invalid repo evidence"),
        ({"kind": "repo", "value": "docs\\file.md"}, "invalid repo evidence"),
        ({"kind": "repo", "value": " docs/proof"}, "invalid repo evidence"),
        ({"kind": "repo", "value": "docs/proof "}, "invalid repo evidence"),
        ({"kind": "repo", "value": "docs/\tproof"}, "invalid repo evidence"),
        ({"kind": "repo", "value": "docs/\nproof"}, "invalid repo evidence"),
        ({"kind": "repo", "value": "docs/\x7fproof"}, "invalid repo evidence"),
        ({"kind": "repo", "value": "."}, "invalid repo evidence"),
        ({"kind": "repo", "value": "./"}, "invalid repo evidence"),
        ({"kind": "repo", "value": "./docs/proof"}, "invalid repo evidence"),
        ({"kind": "repo", "value": "docs//proof"}, "invalid repo evidence"),
        ({"kind": "git", "value": "A" * 40}, "invalid git evidence"),
        ({"kind": "git", "value": "a" * 39}, "invalid git evidence"),
        ({"kind": "https", "value": "http://example.org/proof"}, "invalid https evidence"),
        ({"kind": "https", "value": "https:///missing-host"}, "invalid https evidence"),
        ({"kind": "https", "value": "https://["}, "invalid https evidence"),
        ({"kind": "https", "value": " https://example.org/proof"}, "invalid https evidence"),
        ({"kind": "https", "value": "https://example.org/a b"}, "invalid https evidence"),
        ({"kind": "https", "value": "https://example.org/\tproof"}, "invalid https evidence"),
        ({"kind": "https", "value": "https://example.org/\nproof"}, "invalid https evidence"),
        ({"kind": "https", "value": "https://example.org/\x7fproof"}, "invalid https evidence"),
        ({"kind": "https", "value": "https://example.org\\proof"}, "invalid https evidence"),
        ({"kind": "https", "value": "https://user@example.org/proof"}, "invalid https evidence"),
        ({"kind": "https", "value": "https://user:pass@example.org/proof"}, "invalid https evidence"),
        ({"kind": "https", "value": "https://example.org:bad/proof"}, "invalid https evidence"),
        ({"kind": "https", "value": "https://example.org:99999/proof"}, "invalid https evidence"),
        ({"kind": "file", "value": "proof.txt"}, "invalid evidence kind"),
        ({"kind": "repo", "value": "proof.txt", "extra": True}, "evidence fields"),
        ({"value": "proof.txt"}, "evidence fields"),
        ({"kind": "repo"}, "evidence fields"),
    ],
)
def test_invalid_evidence_is_rejected(evidence: dict, fragment: str) -> None:
    state = _valid_state()
    _unit(state, "U1")["evidence"] = [evidence]
    _assert_error(state, fragment)


def test_syntactically_valid_evidence_need_not_exist_or_be_reachable() -> None:
    state = _valid_state()
    _unit(state, "U1")["evidence"] = [
        {"kind": "repo", "value": "not/a real/file.txt"},
        {"kind": "https", "value": "https://not-a-real-host.invalid/proof"},
    ]
    assert _errors(state) == []


def test_u18_cannot_be_verified_by_a_performative_ledger_transition() -> None:
    state = _valid_state()
    unit = _unit(state, "U18")
    unit["state"] = "verified"
    unit["evidence"] = [
        {
            "kind": "repo",
            "value": "docs/plans/2026-07-21-001-refactor-revise-release-contract-plan.md",
        }
    ]

    _assert_error(
        state,
        "U18 cannot be verified before the authorized durable read-back",
    )


@pytest.mark.parametrize(
    ("target", "extra_key", "fragment"),
    [
        ("top", "extra", "top-level fields"),
        ("unit", "extra", "unit U13 fields"),
        ("audit", "extra", "audit QA-01 fields"),
    ],
)
def test_objects_have_exact_fields(target: str, extra_key: str, fragment: str) -> None:
    state = _valid_state()
    if target == "top":
        state[extra_key] = True
    elif target == "unit":
        _unit(state, "U13")[extra_key] = True
    else:
        _audit(state, "QA-01")[extra_key] = True
    _assert_error(state, fragment)


def test_release_identity_is_exact() -> None:
    state = _valid_state()
    state["release"] = "0.1.0"
    state["schema_version"] = 2
    errors = _errors(state)
    assert any("schema_version must be 1" in error for error in errors)
    assert any("release must be 0.1.0rc1" in error for error in errors)


def test_repository_tracks_all_tests_by_default() -> None:
    ignored = subprocess.run(
        ["git", "check-ignore", "tests/a_future_test.py"],
        cwd=REPO_ROOT,
        text=True,
        capture_output=True,
        check=False,
    )
    assert ignored.returncode == 1, ignored.stdout


def test_ci_runs_release_checker_and_full_nonintegration_suite() -> None:
    workflow = (REPO_ROOT / ".github" / "workflows" / "ci.yml").read_text(encoding="utf-8")
    assert "python tools/check_release_state.py" in workflow
    assert "python -m pytest -p no:capture -q --ignore=tests/integration" in workflow
