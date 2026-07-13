from __future__ import annotations

from typing import Any

import numpy as np


def _validated_inputs(source_mass, target_mass, cost_matrix):
    # Preserve the caller's dtype for exact POT compatibility. TACCO promotes
    # marginals naturally when they are normalized in its dedicated branch.
    source = np.asarray(source_mass).ravel()
    target = np.asarray(target_mass).ravel()
    cost = np.asarray(cost_matrix)

    if cost.shape != (source.size, target.size):
        raise ValueError(
            "Local OT cost shape must equal (source size, target size): "
            f"{cost.shape} vs {(source.size, target.size)}"
        )
    for name, values in (("source mass", source), ("target mass", target), ("cost", cost)):
        if not np.all(np.isfinite(values)):
            raise ValueError(f"Local OT {name} must contain only finite values")
    if np.any(source < 0) or np.any(target < 0):
        raise ValueError("Local OT marginals must be non-negative")
    if float(source.sum()) <= 0 or float(target.sum()) <= 0:
        raise ValueError("Local OT marginals must each have positive total mass")
    return source, target, cost


def _validated_coupling(coupling: Any, expected_shape: tuple[int, int]) -> np.ndarray:
    result = np.asarray(coupling)
    if result.shape != expected_shape:
        raise ValueError(
            f"Local OT coupling has shape {result.shape}, expected {expected_shape}"
        )
    if not np.all(np.isfinite(result)):
        raise ValueError("Local OT coupling must contain only finite values")
    if np.any(result < 0):
        raise ValueError("Local OT coupling must be non-negative")
    return result


def solve_local_ot(
    source_mass,
    target_mass,
    cost_matrix,
    *,
    method: str = "pot",
    pot_reg: float | None = None,
    pot_reg_m: float | None = None,
    pot_reg_type: str = "kl",
    pot_verbose: bool = False,
    pot_num_iter_max: int = 5000,
    reference_measure=None,
) -> np.ndarray:
    """Solve a local coupling with POT or TACCO using one matrix contract."""
    source, target, cost = _validated_inputs(source_mass, target_mass, cost_matrix)
    normalized_method = str(method).strip().lower()

    if normalized_method == "pot":
        if pot_reg is None or pot_reg_m is None:
            raise ValueError("POT local OT requires pot_reg and pot_reg_m")
        import ot

        kwargs = {}
        if reference_measure is not None:
            reference = np.asarray(reference_measure)
            if reference.shape != cost.shape:
                raise ValueError(
                    f"Local OT reference measure has shape {reference.shape}, expected {cost.shape}"
                )
            kwargs["c"] = reference
        coupling = ot.unbalanced.sinkhorn_unbalanced(
            source,
            target,
            cost,
            reg=pot_reg,
            reg_m=pot_reg_m,
            reg_type=pot_reg_type,
            verbose=pot_verbose,
            numItermax=pot_num_iter_max,
            **kwargs,
        )
        return _validated_coupling(coupling, cost.shape)

    if normalized_method == "tacco":
        if reference_measure is not None:
            raise ValueError(
                "TACCO local OT does not support posterior reference-measure conditioning"
            )
        try:
            import tacco
        except ModuleNotFoundError as exc:
            raise ModuleNotFoundError(
                'TACCO local OT requires the optional dependency; install "revise-svc[annotation]"'
            ) from exc

        coupling = tacco.utils.solve_OT(
            source / float(source.sum()),
            target / float(target.sum()),
            cost,
        )
        return _validated_coupling(coupling, cost.shape)

    raise ValueError(
        f"Unsupported local OT method {method!r}; expected one of ['pot', 'tacco']"
    )
