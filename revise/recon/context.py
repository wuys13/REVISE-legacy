from __future__ import annotations

import logging
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Dict, List, Optional

from anndata import AnnData

from revise.svc import SVC


@dataclass
class PipelineContext:
    merged_config: Dict[str, Any]
    raw_config: Dict[str, Any]
    config_path: str
    profile: Optional[str]
    runtime: Dict[str, Any]
    route_key: str
    run_dir: Path
    logger: logging.Logger
    dry_run: bool = False

    runner_config: Any = None
    runner: Any = None
    input_bundle: Any = None
    st_adata: Optional[AnnData] = None
    sc_ref_adata: Optional[AnnData] = None
    real_st_adata: Optional[AnnData] = None
    svc: Optional[SVC] = None

    stage_trace: List[str] = field(default_factory=list)
    quality_metrics: Dict[str, Any] = field(default_factory=dict)
    artifacts: Dict[str, Any] = field(default_factory=dict)
    provenance: Dict[str, Any] = field(default_factory=dict)
    ot_events: List[Dict[str, str | int]] = field(default_factory=list)

    def __post_init__(self) -> None:
        for phase in ("ga", "lr"):
            solver = self.merged_config["ot"][phase]["solver"]
            self.record_ot_event(phase, solver, "requested")

    def record_ot_event(self, phase: str, solver: str, status: str) -> None:
        if phase not in {"ga", "lr"}:
            raise ValueError(f"Unknown OT phase {phase!r}; expected 'ga' or 'lr'")
        if status not in {"requested", "attempted", "completed"}:
            raise ValueError(f"Unknown OT event status {status!r}")

        expected_solver = str(self.merged_config["ot"][phase]["solver"])
        normalized_solver = str(solver).strip().lower()
        if normalized_solver != expected_solver:
            raise ValueError(
                f"OT {phase} event solver {normalized_solver!r} does not match "
                f"configured solver {expected_solver!r}"
            )

        phase_events = [event for event in self.ot_events if event["phase"] == phase]
        if status == "requested":
            if phase_events:
                raise ValueError(f"OT {phase} requested must be recorded exactly once")
            call = 0
        elif not phase_events or phase_events[0]["status"] != "requested":
            raise ValueError(f"OT {phase} requested must be recorded before {status}")
        elif status == "attempted":
            if phase_events[-1]["status"] == "attempted":
                raise ValueError(
                    f"OT {phase} attempted cannot repeat before completed"
                )
            if phase == "ga" and any(
                event["status"] == "attempted" for event in phase_events
            ):
                raise ValueError("OT ga can be attempted only once")
            call = 1 + sum(
                event["status"] == "attempted" for event in phase_events
            )
        else:
            if phase_events[-1]["status"] != "attempted":
                raise ValueError(
                    f"OT {phase} completed requires a preceding attempted"
                )
            call = int(phase_events[-1]["call"])

        self.ot_events.append(
            {
                "phase": phase,
                "solver": normalized_solver,
                "status": status,
                "call": call,
            }
        )

    @property
    def io(self) -> Dict[str, Any]:
        return self.merged_config.get("io", {})

    @property
    def columns(self) -> Dict[str, Any]:
        return self.merged_config.get("columns", {})

    @property
    def compatibility_mode(self) -> bool:
        return bool(self.runtime.get("compatibility_mode", False))

    @property
    def route(self) -> Dict[str, Any]:
        return {
            "platform": self.runtime.get("platform"),
            "confounding": self.runtime.get("confounding"),
            "mode": self.runtime.get("mode"),
            "task": self.runtime.get("task"),
            "svc_kind": self.runtime.get("svc_kind"),
            "strategy": self.runtime.get("strategy"),
            "platform_adapter": self.runtime.get("platform_adapter"),
            "cf_strategy": self.runtime.get("cf_strategy"),
            "compatibility_mode": self.runtime.get("compatibility_mode"),
        }
