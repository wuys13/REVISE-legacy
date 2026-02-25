from __future__ import annotations

from pathlib import Path

from revise.backend.contracts import EvaluationPolicy
from revise.backend.contracts import InputValidationPolicy


REQUIRED_IO_BY_MODE_TASK = {
    ("application", "sp_svc"): {"st_file", "sc_ref_file"},
    ("application", "sc_svc"): {"st_file", "sc_ref_file"},
    ("application", "sc_svc_sr"): {"st_file", "sc_ref_file"},
    ("benchmark", "sp_svc"): {"st_file", "sc_ref_file", "gt_svc_file"},
    ("benchmark", "sc_svc_sr"): {"st_file", "sc_ref_file", "gt_svc_file", "spot_size"},
    ("benchmark", "sc_svc_impute"): {"st_file", "sc_ref_file", "gt_svc_file"},
}


class ModeValidationPolicy(InputValidationPolicy):
    def validate(self, ctx) -> None:
        runtime = ctx.runtime
        mode = runtime.get("mode")
        if mode not in {"application", "benchmark"}:
            raise ValueError(f"Unsupported mode: {mode}")
        task = runtime.get("task")
        if task in (None, ""):
            raise ValueError("runtime.task is required")

        io_cfg = ctx.io
        data_root = io_cfg.get("data_root")
        if not data_root:
            raise ValueError("io.data_root is required")
        if not Path(data_root).exists():
            raise FileNotFoundError(f"io.data_root does not exist: {data_root}")

        sample_name = io_cfg.get("sample_name")
        if not sample_name:
            raise ValueError("io.sample_name is required")

        key = (mode, task)
        if key not in REQUIRED_IO_BY_MODE_TASK:
            supported = sorted(f"{m}:{t}" for (m, t) in REQUIRED_IO_BY_MODE_TASK.keys())
            raise ValueError(
                f"Unsupported mode/task combination: {mode}:{task}. "
                f"Supported combinations: {supported}"
            )

        required = REQUIRED_IO_BY_MODE_TASK[key]
        missing = sorted(k for k in required if io_cfg.get(k) in (None, ""))
        if missing:
            raise ValueError(
                f"Missing required io keys for {mode}:{task}: {missing}"
            )


class ModeEvaluationPolicy(EvaluationPolicy):
    def should_evaluate(self, ctx) -> bool:
        runtime = ctx.runtime
        if runtime.get("mode") == "benchmark":
            return True
        return bool(ctx.merged_config.get("benchmark", {}).get("evaluate", False))
