from __future__ import annotations

import json
import sys
import tempfile
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from revise.config.loader import ConfigError
from revise.config.loader import load_raw_config
from revise.framework import REVISEPipeline
from revise.recon.pipeline import UnifiedReconstructionPipeline


EXPECTED_STAGE_ORDER = [
    "validate_inputs",
    "global_anchoring",
    "prepare_local_units",
    "build_graph",
    "build_ot_problem",
    "solve_ot",
    "update_expression",
    "finalize_svc",
    "evaluate_if_needed",
]


def validate_stage_order() -> dict:
    ok = UnifiedReconstructionPipeline.STAGE_ORDER == EXPECTED_STAGE_ORDER
    return {
        "check": "fixed_stage_order",
        "ok": ok,
        "expected": EXPECTED_STAGE_ORDER,
        "actual": UnifiedReconstructionPipeline.STAGE_ORDER,
    }


def validate_router_and_dry_runs(config_path: str) -> dict:
    raw = load_raw_config(config_path)
    router = raw.get("router", {})

    pipeline = REVISEPipeline(config_path=config_path)
    sample_name = raw.get("defaults", {}).get("io", {}).get("sample_name", "P2CRC")
    data_root = raw.get("defaults", {}).get("io", {}).get("data_root", "raw_data")

    checks = []
    for platform, conf_map in router.items():
        for confounding in conf_map.keys():
            svc = pipeline.run(
                profile=None,
                runtime_overrides={"platform": platform, "confounding": confounding},
                io_overrides={"data_root": data_root, "sample_name": sample_name},
                dry_run=True,
            )
            checks.append(
                {
                    "platform": platform,
                    "confounding": confounding,
                    "svc_kind": svc.svc_kind,
                    "run_dir": svc.provenance.get("run_dir"),
                    "ok": True,
                }
            )

    return {
        "check": "router_dry_run_matrix",
        "ok": True,
        "count": len(checks),
        "routes": checks,
    }


def validate_locked_params(config_path: str) -> dict:
    pipeline = REVISEPipeline(config_path=config_path)
    try:
        pipeline.run(
            runtime_overrides={"platform": "hST", "confounding": "bin2cell"},
            io_overrides={"data_root": "raw_data", "sample_name": "P2CRC"},
            set_overrides=["ot.local.reg=0.7"],
            dry_run=True,
        )
    except ConfigError:
        return {"check": "locked_params", "ok": True}

    return {"check": "locked_params", "ok": False, "reason": "locked key override was accepted"}


def validate_hyperresolution_routing(config_path: str) -> dict:
    pipeline = REVISEPipeline(config_path=config_path)
    svc = pipeline.run(
        profile="application_sc_hyper",
        io_overrides={"data_root": "raw_data", "sample_name": "P2CRC"},
        dry_run=True,
    )
    strategy = svc.provenance.get("route", {}).get("strategy")
    ok = strategy == "ScSvcHyperApplicationStrategy"
    return {
        "check": "hyperresolution_route",
        "ok": ok,
        "expected_strategy": "ScSvcHyperApplicationStrategy",
        "actual_strategy": strategy,
    }


def validate_plugin_chain(config_path: str) -> dict:
    raw = load_raw_config(config_path)
    expected = raw["router"]["iST"]["segmentation"]

    pipeline = REVISEPipeline(config_path=config_path)
    svc = pipeline.run(
        profile="application_sc",
        io_overrides={"data_root": "raw_data", "sample_name": "P2CRC"},
        dry_run=True,
    )
    route = svc.provenance.get("route", {})
    checks = {
        "platform_adapter": route.get("platform_adapter"),
        "cf_strategy": route.get("cf_strategy"),
        "ot_solver": route.get("ot_solver"),
    }
    ok = checks == {
        "platform_adapter": expected["platform_adapter"],
        "cf_strategy": expected["cf_strategy"],
        "ot_solver": expected["ot_solver"],
    }
    return {
        "check": "plugin_chain_route",
        "ok": ok,
        "expected": {
            "platform_adapter": expected["platform_adapter"],
            "cf_strategy": expected["cf_strategy"],
            "ot_solver": expected["ot_solver"],
        },
        "actual": checks,
    }


def validate_mode_task_fail_fast(config_path: str) -> dict:
    pipeline = REVISEPipeline(config_path=config_path)
    try:
        pipeline.run(
            profile="benchmark_seg",
            io_overrides={"data_root": "raw_data", "sample_name": "P2CRC", "gt_svc_file": ""},
            dry_run=True,
        )
    except ValueError as exc:
        msg = str(exc)
        ok = "benchmark:sp_svc" in msg and "gt_svc_file" in msg
        return {
            "check": "mode_task_fail_fast",
            "ok": ok,
            "error": msg,
        }
    return {
        "check": "mode_task_fail_fast",
        "ok": False,
        "reason": "missing task-scoped io key did not raise",
    }


def validate_yaml_unknown_key_fail_fast(config_path: str) -> dict:
    cfg_text = Path(config_path).read_text(encoding="utf-8")
    bad_cfg = f"extra_root: true\n{cfg_text}"
    with tempfile.TemporaryDirectory() as td:
        bad_path = Path(td) / "bad_revise.yaml"
        bad_path.write_text(bad_cfg, encoding="utf-8")
        try:
            load_raw_config(str(bad_path))
        except ConfigError as exc:
            return {
                "check": "yaml_unknown_key_fail_fast",
                "ok": "extra_root" in str(exc),
                "error": str(exc),
            }
    return {
        "check": "yaml_unknown_key_fail_fast",
        "ok": False,
        "reason": "unknown root key was accepted",
    }


def main() -> None:
    config_path = str(REPO_ROOT / "revise" / "revise.yaml")
    results = [
        validate_stage_order(),
        validate_router_and_dry_runs(config_path),
        validate_locked_params(config_path),
        validate_hyperresolution_routing(config_path),
        validate_plugin_chain(config_path),
        validate_mode_task_fail_fast(config_path),
        validate_yaml_unknown_key_fail_fast(config_path),
    ]
    report = {
        "ok": all(item["ok"] for item in results),
        "results": results,
    }
    print(json.dumps(report, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
