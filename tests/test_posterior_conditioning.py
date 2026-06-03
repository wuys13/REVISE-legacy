import numpy as np
import pytest
from types import SimpleNamespace

from revise.backend.ops.posterior_conditioning import (
    condition_cost_matrix,
    get_posterior_matrix,
    neighbor_posterior_affinity,
    posterior_conditioning_mode,
    posterior_conditioning_strict,
    posterior_reference_allocation,
    reference_measure_from_marginals,
)


class DummyAdata:
    def __init__(self, values, key="Level1"):
        self.obsm = {key: np.asarray(values, dtype=np.float64)}
        self.n_obs = self.obsm[key].shape[0]


def test_get_posterior_matrix_normalizes_rows_and_repairs_zero_rows():
    adata = DummyAdata([[2.0, 1.0], [0.0, 0.0]])

    posterior = get_posterior_matrix(adata, "Level1")

    np.testing.assert_allclose(posterior[0], [2.0 / 3.0, 1.0 / 3.0])
    np.testing.assert_allclose(posterior[1], [0.5, 0.5])
    np.testing.assert_allclose(posterior.sum(axis=1), [1.0, 1.0])


def test_neighbor_posterior_affinity_uses_topk_neighbor_indices():
    q = np.array(
        [
            [1.0, 0.0],
            [0.2, 0.8],
        ]
    )
    neighbor_idx = np.array([[0, 1], [1, 0]])

    affinity = neighbor_posterior_affinity(q, neighbor_idx, min_affinity=0.0)

    expected = np.array(
        [
            [1.0, 0.2],
            [0.68, 0.2],
        ]
    )
    np.testing.assert_allclose(affinity, expected)


def test_condition_cost_matrix_penalizes_low_posterior_affinity():
    cost = np.array([[1.0, 1.0]])
    affinity = np.array([[1.0, 0.25]])

    conditioned = condition_cost_matrix(cost, affinity, strength=0.5)

    assert conditioned[0, 0] == 1.0
    assert conditioned[0, 1] > conditioned[0, 0]


def test_reference_measure_preserves_outer_product_total_mass():
    source = np.array([0.4, 0.6])
    target = np.array([0.25, 0.75])
    affinity = np.array([[1.0, 0.5], [0.25, 1.0]])

    reference = reference_measure_from_marginals(source, target, affinity)

    assert reference.shape == (2, 2)
    np.testing.assert_allclose(reference.sum(), np.outer(source, target).sum())
    assert np.all(reference > 0)
    assert reference[0, 0] > reference[1, 0]


def test_posterior_reference_allocation_matches_legacy_sr_formula():
    spot_expression = np.array(
        [
            [10.0, 5.0],
            [3.0, 7.0],
        ]
    )
    posterior = np.array(
        [
            [0.8, 0.2],
            [0.1, 0.9],
        ]
    )
    reference_profiles = np.array(
        [
            [2.0, 1.0],
            [1.0, 3.0],
        ]
    )

    allocated = posterior_reference_allocation(
        spot_expression,
        posterior,
        reference_profiles,
    )

    expected = posterior[:, np.newaxis, :] * reference_profiles.T
    expected = expected / (np.sum(expected, axis=2, keepdims=True) + 1e-10)
    expected = expected * spot_expression[:, :, np.newaxis]
    np.testing.assert_allclose(allocated, expected)


def test_posterior_reference_allocation_beta_changes_reference_weights():
    spot_expression = np.array([[10.0]])
    posterior = np.array([[0.8, 0.2]])
    reference_profiles = np.array([[1.0], [1.0]])

    unchanged = posterior_reference_allocation(spot_expression, posterior, reference_profiles)
    sharpened = posterior_reference_allocation(spot_expression, posterior, reference_profiles, beta=2.0)

    assert sharpened[0, 0, 0] > unchanged[0, 0, 0]
    np.testing.assert_allclose(sharpened.sum(axis=2), spot_expression)


def test_posterior_conditioning_mode_treats_yaml_false_as_off():
    config = SimpleNamespace(
        posterior_conditioning_enabled=True,
        posterior_conditioning_mode="false",
    )

    assert posterior_conditioning_mode(config) == "off"


def test_posterior_conditioning_strict_defaults_false_and_reads_config():
    assert posterior_conditioning_strict(SimpleNamespace()) is False
    assert posterior_conditioning_strict(SimpleNamespace(posterior_conditioning_strict=True)) is True


def test_posterior_conditioning_mode_rejects_combined_both_mode():
    config = SimpleNamespace(
        posterior_conditioning_enabled=True,
        posterior_conditioning_mode="both",
    )

    with pytest.raises(ValueError, match="posterior_conditioning_mode must be one of"):
        posterior_conditioning_mode(config)
