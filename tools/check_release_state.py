#!/usr/bin/env python3
"""Validate the tracked 0.1.0rc1 release coordination ledger."""

from __future__ import annotations

import json
import re
import sys
import unicodedata
from collections import Counter
from pathlib import Path, PurePosixPath
from urllib.parse import urlsplit


REPO_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_STATE_PATH = REPO_ROOT / "release" / "0.1.0rc1" / "status.json"

EXPECTED_GRAPH = {
    "U13": [],
    "U1": ["U13"],
    "U2": ["U1"],
    "U3": ["U2"],
    "U4": ["U2"],
    "U5": ["U1"],
    "U14": ["U2"],
    "U15": ["U3", "U14"],
    "U6": ["U2", "U3"],
    "U7": ["U2", "U3", "U15"],
    "U8": ["U2", "U7"],
    "U9": ["U2", "U7", "U8"],
    "U10": ["U4", "U6", "U7", "U15"],
    "U16": ["U7"],
    "U17": ["U3", "U6", "U8", "U9", "U10", "U16"],
    "U11": [
        "U3", "U4", "U5", "U6", "U7", "U8", "U9", "U10",
        "U14", "U15", "U16", "U17",
    ],
    "U18": ["U11", "U17"],
    "U19": ["U17", "U18"],
    "U12": ["U13", "U19"],
}

AUDIT_COUNTS = {
    "ARCH": 4,
    "DATA": 4,
    "DOC": 10,
    "GOV": 4,
    "NEW": 9,
    "PERF": 6,
    "PKG": 4,
    "QA": 4,
    "REP": 3,
    "REPO": 7,
    "SCI": 7,
    "WEB": 4,
}
EXPECTED_AUDIT_IDS = {
    f"{prefix}-{number:02d}"
    for prefix, count in AUDIT_COUNTS.items()
    for number in range(1, count + 1)
}

ACTIVE_ASSIGNMENTS = {
    "U1": ["QA-01", "GOV-02"],
    "U2": ["ARCH-02", "SCI-06"],
    "U3": ["NEW-04", "NEW-06"],
    "U4": ["SCI-04", "SCI-05"],
    "U5": ["PERF-01"],
    "U14": ["SCI-07", "DATA-02"],
    "U15": ["SCI-02", "NEW-01", "NEW-02", "NEW-05"],
    "U6": ["PERF-02"],
    "U7": ["ARCH-01", "REP-03", "NEW-07"],
    "U8": ["DATA-01"],
    "U9": ["DATA-03", "DATA-04", "PKG-01"],
    "U10": ["REP-01", "REP-02"],
    "U16": ["QA-02"],
    "U17": ["PKG-02", "PKG-04", "QA-03", "NEW-08", "GOV-01"],
    "U11": [
        "SCI-03", "NEW-03", "DOC-02", "DOC-03", "DOC-04", "DOC-05",
        "DOC-07", "DOC-09", "QA-04", "GOV-03",
    ],
    "U18": ["REPO-04"],
    "U19": ["REPO-01", "REPO-02", "REPO-03", "REPO-05", "REPO-06"],
    "U12": ["PKG-03", "DOC-06", "WEB-01", "WEB-03", "REPO-07", "GOV-04"],
    "U13": [],
}
DEFERRED_AUDITS = {
    "ARCH-03", "ARCH-04", "DOC-08", "PERF-03", "PERF-04", "PERF-05", "PERF-06",
}
CONTEXT_AUDITS = {"DOC-01", "DOC-10", "WEB-02"}
HEALTHY_AUDITS = {"WEB-04"}
OUT_OF_SCOPE_AUDITS = {"SCI-01", "NEW-09"}
EXPECTED_AUDITS = {
    audit_id: ("active", unit_id, None)
    for unit_id, audit_ids in ACTIVE_ASSIGNMENTS.items()
    for audit_id in audit_ids
}
EXPECTED_AUDITS.update(
    {audit_id: ("deferred", None, None) for audit_id in DEFERRED_AUDITS}
)
EXPECTED_AUDITS.update(
    {audit_id: ("context", None, None) for audit_id in CONTEXT_AUDITS}
)
EXPECTED_AUDITS["WEB-02"] = ("context", None, "WEB-01")
EXPECTED_AUDITS.update(
    {audit_id: ("healthy", None, None) for audit_id in HEALTHY_AUDITS}
)
EXPECTED_AUDITS.update(
    {audit_id: ("out_of_scope", None, None) for audit_id in OUT_OF_SCOPE_AUDITS}
)

TOP_FIELDS = {"schema_version", "release", "units", "audit_dispositions"}
UNIT_FIELDS = {"id", "state", "depends_on", "owner", "evidence", "blocker_reason"}
EVIDENCE_FIELDS = {"kind", "value"}
AUDIT_FIELDS = {"id", "disposition", "unit", "reason", "related_id"}
UNIT_STATES = {"pending", "in_progress", "verified", "blocked", "deferred", "out_of_scope"}
BLOCKED_STATES = {"blocked", "deferred", "out_of_scope"}
ACTIVE_UNIT_STATES = {"in_progress", "verified"}
AUDIT_DISPOSITIONS = {"active", "deferred", "context", "healthy", "out_of_scope"}


def _reject_duplicate_keys(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError(f"duplicate JSON key: {key}")
        result[key] = value
    return result


def load_json(path: Path) -> dict:
    with path.open(encoding="utf-8") as handle:
        return json.load(handle, object_pairs_hook=_reject_duplicate_keys)


def _inventory_errors(label: str, actual: list, expected: set[str]) -> list[str]:
    counts = Counter(value for value in actual if isinstance(value, str))
    duplicates = sorted(value for value, count in counts.items() if count > 1)
    missing = sorted(expected - set(counts))
    unknown = sorted(set(counts) - expected)
    errors = []
    if duplicates:
        errors.append(f"duplicate {label} IDs: {', '.join(duplicates)}")
    if missing:
        errors.append(f"missing {label} IDs: {', '.join(missing)}")
    if unknown:
        errors.append(f"unknown {label} IDs: {', '.join(unknown)}")
    return errors


def _valid_repo_locator(value: object) -> bool:
    if not isinstance(value, str) or not value or "\\" in value:
        return False
    if value != value.strip() or any(
        unicodedata.category(character) == "Cc" for character in value
    ):
        return False
    path = PurePosixPath(value)
    return (
        value != "."
        and not path.is_absolute()
        and ".." not in path.parts
        and path.as_posix() == value
    )


def _valid_https_locator(value: object) -> bool:
    if not isinstance(value, str):
        return False
    if "\\" in value or any(
        character.isspace() or unicodedata.category(character) == "Cc"
        for character in value
    ):
        return False
    try:
        parsed = urlsplit(value)
        hostname = parsed.hostname
        parsed.port
    except ValueError:
        return False
    return (
        parsed.scheme == "https"
        and bool(hostname)
        and parsed.username is None
        and parsed.password is None
    )


def _validate_evidence(unit_id: str, evidence: object) -> list[str]:
    if not isinstance(evidence, list):
        return [f"unit {unit_id} evidence must be a list"]
    errors = []
    for index, item in enumerate(evidence):
        label = f"unit {unit_id} evidence[{index}]"
        if not isinstance(item, dict):
            errors.append(f"{label} must be an object")
            continue
        if set(item) != EVIDENCE_FIELDS:
            errors.append(f"{label} evidence fields must be exactly kind,value")
            continue
        kind = item["kind"]
        value = item["value"]
        if not isinstance(kind, str) or kind not in {"repo", "git", "https"}:
            errors.append(f"{label} has invalid evidence kind: {kind}")
        elif kind == "repo" and not _valid_repo_locator(value):
            errors.append(f"{label} has invalid repo evidence: {value}")
        elif kind == "git" and not (
            isinstance(value, str) and re.fullmatch(r"[0-9a-f]{40}", value)
        ):
            errors.append(f"{label} has invalid git evidence: {value}")
        elif kind == "https" and not _valid_https_locator(value):
            errors.append(f"{label} has invalid https evidence: {value}")
    return errors


def validate_release_state(data: object) -> list[str]:
    if not isinstance(data, dict):
        return ["top-level release state must be an object"]

    errors = []
    if set(data) != TOP_FIELDS:
        errors.append(f"top-level fields must be exactly: {', '.join(sorted(TOP_FIELDS))}")
    if data.get("schema_version") != 1:
        errors.append("schema_version must be 1")
    if data.get("release") != "0.1.0rc1":
        errors.append("release must be 0.1.0rc1")

    units = data.get("units")
    if not isinstance(units, list):
        errors.append("units must be a list")
        units = []
    unit_ids = [unit.get("id") for unit in units if isinstance(unit, dict)]
    errors.extend(_inventory_errors("unit", unit_ids, set(EXPECTED_GRAPH)))

    unit_by_id = {}
    in_progress = []
    for index, unit in enumerate(units):
        if not isinstance(unit, dict):
            errors.append(f"unit[{index}] must be an object")
            continue
        unit_id = unit.get("id")
        label = unit_id if isinstance(unit_id, str) else f"unit[{index}]"
        if set(unit) != UNIT_FIELDS:
            errors.append(f"unit {label} fields must be exactly: {', '.join(sorted(UNIT_FIELDS))}")
        if isinstance(unit_id, str) and unit_id not in unit_by_id:
            unit_by_id[unit_id] = unit

        state = unit.get("state")
        if not isinstance(state, str) or state not in UNIT_STATES:
            errors.append(f"unit {label} has invalid state: {state}")
        if state == "in_progress":
            in_progress.append(label)

        owner = unit.get("owner")
        if owner is not None and not isinstance(owner, str):
            errors.append(f"unit {label} owner must be null or string")
        if isinstance(state, str) and state in ACTIVE_UNIT_STATES and not (
            isinstance(owner, str) and owner.strip()
        ):
            errors.append(f"{state} unit {label} requires non-empty owner")

        reason = unit.get("blocker_reason")
        if isinstance(state, str) and state in BLOCKED_STATES:
            if not isinstance(reason, str) or not reason.strip():
                errors.append(f"{state} unit {label} requires non-empty blocker_reason")
        elif reason is not None:
            errors.append(f"unit {label} in state {state} requires blocker_reason=null")

        evidence = unit.get("evidence")
        errors.extend(_validate_evidence(label, evidence))
        if state == "verified" and isinstance(evidence, list) and not evidence:
            errors.append(f"verified unit {label} requires evidence")
        if unit_id == "U18" and state == "verified":
            errors.append(
                "U18 cannot be verified before the authorized durable read-back "
                "and atomic notebook transformation gate is implemented"
            )

        dependencies = unit.get("depends_on")
        if not isinstance(dependencies, list):
            errors.append(f"unit {label} depends_on must be a list")
            continue
        dependency_counts = Counter(
            dependency for dependency in dependencies if isinstance(dependency, str)
        )
        duplicates = sorted(
            dependency for dependency, count in dependency_counts.items() if count > 1
        )
        unknown = sorted(set(dependency_counts) - set(EXPECTED_GRAPH))
        if duplicates:
            errors.append(f"unit {label} has duplicate dependencies: {', '.join(duplicates)}")
        if unknown:
            errors.append(f"unit {label} has unknown dependencies: {', '.join(unknown)}")
        if (
            isinstance(unit_id, str)
            and unit_id in EXPECTED_GRAPH
            and dependencies != EXPECTED_GRAPH[unit_id]
        ):
            errors.append(
                f"unit {label} dependency graph mismatch: expected "
                f"{EXPECTED_GRAPH[unit_id]}, got {dependencies}"
            )

    if len(in_progress) > 1:
        errors.append(f"multiple in_progress units: {', '.join(in_progress)}")

    for unit_id, unit in unit_by_id.items():
        unit_state = unit.get("state")
        if not isinstance(unit_state, str) or unit_state not in ACTIVE_UNIT_STATES:
            continue
        for dependency in EXPECTED_GRAPH.get(unit_id, []):
            dependency_unit = unit_by_id.get(dependency)
            if not dependency_unit or dependency_unit.get("state") != "verified":
                errors.append(f"{unit_id} dependency {dependency} is not verified")

    audits = data.get("audit_dispositions")
    if not isinstance(audits, list):
        errors.append("audit_dispositions must be a list")
        audits = []
    audit_ids = [audit.get("id") for audit in audits if isinstance(audit, dict)]
    errors.extend(_inventory_errors("audit", audit_ids, EXPECTED_AUDIT_IDS))

    for index, audit in enumerate(audits):
        if not isinstance(audit, dict):
            errors.append(f"audit_dispositions[{index}] must be an object")
            continue
        audit_id = audit.get("id")
        label = audit_id if isinstance(audit_id, str) else f"audit[{index}]"
        if set(audit) != AUDIT_FIELDS:
            errors.append(f"audit {label} fields must be exactly: {', '.join(sorted(AUDIT_FIELDS))}")
        disposition = audit.get("disposition")
        unit_id = audit.get("unit")
        if not isinstance(disposition, str) or disposition not in AUDIT_DISPOSITIONS:
            errors.append(f"audit {label} has invalid disposition: {disposition}")
        if disposition == "active":
            if not isinstance(unit_id, str) or unit_id not in EXPECTED_GRAPH:
                errors.append(f"active audit {label} must reference a known unit")
        elif unit_id is not None:
            errors.append(f"non-active audit {label} requires unit=null")
        reason = audit.get("reason")
        if not isinstance(reason, str) or not reason.strip():
            errors.append(f"audit {label} requires non-empty reason")
        related_id = audit.get("related_id")
        if related_id is not None and (
            not isinstance(related_id, str) or related_id not in EXPECTED_AUDIT_IDS
        ):
            errors.append(f"audit {label} has unknown related_id: {related_id}")
        if isinstance(audit_id, str) and audit_id in EXPECTED_AUDITS:
            expected = EXPECTED_AUDITS[audit_id]
            actual = (disposition, unit_id, related_id)
            if actual != expected:
                errors.append(
                    f"audit mapping mismatch for {label}: expected {expected}, got {actual}"
                )

    return errors


def main(argv: list[str] | None = None) -> int:
    args = sys.argv[1:] if argv is None else argv
    if len(args) > 1:
        print("usage: python tools/check_release_state.py [status.json]", file=sys.stderr)
        return 2
    path = Path(args[0]) if args else DEFAULT_STATE_PATH
    try:
        state = load_json(path)
    except (OSError, ValueError, json.JSONDecodeError) as exc:
        print(f"invalid release state: {exc}", file=sys.stderr)
        return 1
    errors = validate_release_state(state)
    if errors:
        print("invalid release state:", file=sys.stderr)
        for error in errors:
            print(f"- {error}", file=sys.stderr)
        return 1
    print(
        f"valid release state: {state['release']} "
        f"({len(state['units'])} units, {len(state['audit_dispositions'])} audits)"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
