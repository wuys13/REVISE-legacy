from __future__ import annotations

import warnings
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
    for name, values in (("source mass", source), ("target mass", target)):
        if not np.all(np.isfinite(values)):
            raise ValueError(f"Local OT {name} must contain only finite values")
    if np.isnan(cost).any() or np.isneginf(cost).any():
        raise ValueError("Local OT cost must not contain NaN or negative infinity")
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


def stabilize_local_ot_support(
    source_mass: Any, target_mass: Any, valid_support_mask: Any
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Remove zero-mass and unsupported rows and columns from an OT support."""
    source = np.asarray(source_mass).ravel()
    target = np.asarray(target_mass).ravel()
    support = np.asarray(valid_support_mask, dtype=bool)
    expected_shape = (source.size, target.size)
    if support.shape != expected_shape:
        raise ValueError(
            f"valid_support_mask shape {support.shape} != {expected_shape}"
        )

    source_active = source > 0
    target_active = target > 0
    while True:
        current = support & source_active[:, None] & target_active[None, :]
        next_source = source_active & current.any(axis=1)
        next_target = target_active & current.any(axis=0)
        if np.array_equal(next_source, source_active) and np.array_equal(
            next_target, target_active
        ):
            break
        source_active = next_source
        target_active = next_target

    source_idx = np.flatnonzero(source_active)
    target_idx = np.flatnonzero(target_active)
    return source_idx, target_idx, support[np.ix_(source_idx, target_idx)]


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
    valid_support_mask=None,
) -> np.ndarray:
    """Solve a local coupling with POT or TACCO using one matrix contract."""
    source, target, cost = _validated_inputs(source_mass, target_mass, cost_matrix)
    full_shape = cost.shape
    normalized_method = str(method).strip().lower()

    if normalized_method not in {"pot", "tacco"}:
        raise ValueError(
            f"Unsupported local OT method {method!r}; expected one of ['pot', 'tacco']"
        )
    if normalized_method == "pot" and (pot_reg is None or pot_reg_m is None):
        raise ValueError("POT local OT requires pot_reg and pot_reg_m")
    if normalized_method == "tacco" and reference_measure is not None:
        raise ValueError(
            "TACCO local OT does not support posterior reference-measure conditioning"
        )

    reference = None
    if reference_measure is not None:
        reference = np.asarray(reference_measure)
        if reference.shape != full_shape:
            raise ValueError(
                f"Local OT reference measure has shape {reference.shape}, "
                f"expected {full_shape}"
            )

    if valid_support_mask is None:
        support = np.ones(full_shape, dtype=bool)
        source_idx = np.arange(source.size)
        target_idx = np.arange(target.size)
    else:
        support = np.asarray(valid_support_mask, dtype=bool)
        source_idx, target_idx, _ = stabilize_local_ot_support(
            source, target, support
        )
        if source_idx.size == 0 or target_idx.size == 0:
            return np.zeros(full_shape, dtype=np.float64)

    active_source = source[source_idx]
    active_target = target[target_idx]
    active_cost = cost[np.ix_(source_idx, target_idx)]
    if normalized_method == "tacco" or not np.issubdtype(
        active_cost.dtype, np.floating
    ):
        active_cost = active_cost.astype(np.float64, copy=True)
    else:
        active_cost = active_cost.copy()
    active_support = support[np.ix_(source_idx, target_idx)]
    if not np.all(np.isfinite(active_cost[active_support])):
        raise ValueError("valid local OT costs must be finite")
    if np.any(active_cost[active_support] < 0):
        raise ValueError("valid local OT costs must be non-negative")
    active_cost[~active_support] = np.inf

    reference_active = None
    if reference is not None:
        reference_active = reference[np.ix_(source_idx, target_idx)]

    source_norm = None
    target_norm = None
    if normalized_method == "pot":
        import ot

        kwargs = {}
        if reference_active is not None:
            kwargs["c"] = reference_active
        active_coupling = ot.unbalanced.sinkhorn_unbalanced(
            active_source,
            active_target,
            active_cost,
            reg=pot_reg,
            reg_m=pot_reg_m,
            reg_type=pot_reg_type,
            verbose=pot_verbose,
            numItermax=pot_num_iter_max,
            **kwargs,
        )
    else:
        try:
            import tacco
        except ModuleNotFoundError as exc:
            raise ModuleNotFoundError(
                'TACCO local OT requires the optional dependency; install "revise-svc[annotation]"'
            ) from exc

        source_norm = active_source / float(active_source.sum())
        target_norm = active_target / float(active_target.sum())
        with warnings.catch_warnings(record=True) as caught_warnings:
            warnings.simplefilter("always")
            active_coupling = tacco.utils.solve_OT(
                source_norm,
                target_norm,
                active_cost,
            )
        numerical_warnings = [
            str(item.message)
            for item in caught_warnings
            if "Numerical errors at iteration" in str(item.message)
        ]
        if numerical_warnings:
            raise ValueError(
                f"TACCO local OT failed: {numerical_warnings[0]}"
            )
        for item in caught_warnings:
            warnings.warn(item.message, item.category, stacklevel=2)

    active_coupling = _validated_coupling(active_coupling, active_cost.shape)
    invalid_mass = float(np.abs(active_coupling[~active_support]).sum())
    if invalid_mass > 1e-12:
        raise ValueError(
            "Local OT coupling assigns mass to invalid support: "
            f"{invalid_mass:.6g} > 1e-12"
        )
    active_coupling = active_coupling.copy()
    active_coupling[~active_support] = 0.0

    if normalized_method == "tacco":
        total_error = abs(float(active_coupling.sum()) - 1.0)
        source_error = np.abs(active_coupling.sum(axis=1) - source_norm)
        target_error = np.abs(active_coupling.sum(axis=0) - target_norm)
        source_l1 = float(source_error.sum())
        source_max = float(source_error.max())
        target_l1 = float(target_error.sum())
        target_max = float(target_error.max())
        support_count = f"{int(active_support.sum())}/{active_support.size}"
        if total_error > 1e-6:
            raise ValueError(
                "TACCO coupling total-mass validation failed: "
                f"error={total_error:.6g} > 1e-6, "
                f"source_max_abs={source_max:.6g}, "
                f"target_max_abs={target_max:.6g}, "
                f"support_edges={support_count}"
            )
        if source_l1 > 1e-2 or source_max > 5e-3:
            raise ValueError(
                "TACCO source marginal validation failed: "
                f"l1={source_l1:.6g}, max_abs={source_max:.6g}, "
                f"support_edges={support_count}"
            )
        if target_l1 > 1e-6 or target_max > 1e-6:
            raise ValueError(
                "TACCO target marginal validation failed: "
                f"l1={target_l1:.6g}, max_abs={target_max:.6g}, "
                f"support_edges={support_count}"
            )

    coupling = np.zeros(full_shape, dtype=active_coupling.dtype)
    coupling[np.ix_(source_idx, target_idx)] = active_coupling
    return coupling
