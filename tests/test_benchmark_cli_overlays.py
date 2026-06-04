from types import SimpleNamespace

import pytest

from benchmark_main import _build_cli_set_overrides


def _args(**overrides):
    base = {
        "confounding": "segmentation",
        "posterior_mode": "cost",
        "posterior_key": None,
        "posterior_beta": None,
        "posterior_min_affinity": None,
        "posterior_cost_strength": None,
        "posterior_strict": False,
        "sr_refinement_preset": None,
        "set_overrides": [],
    }
    base.update(overrides)
    return SimpleNamespace(**base)


def test_default_posterior_mode_is_cost():
    overrides = _build_cli_set_overrides(_args())

    assert "posterior_conditioning.enabled=true" in overrides
    assert "posterior_conditioning.mode=cost" in overrides


def test_posterior_mode_builds_unified_overrides_for_any_confounding():
    overrides = _build_cli_set_overrides(
        _args(
            confounding="gene_panel",
            posterior_mode="reference",
            posterior_key="Level1",
            posterior_beta=1.5,
            posterior_strict=True,
        )
    )

    assert "posterior_conditioning.enabled=true" in overrides
    assert "posterior_conditioning.mode=reference" in overrides
    assert "posterior_conditioning.posterior_key=Level1" in overrides
    assert "posterior_conditioning.beta=1.5" in overrides
    assert "posterior_conditioning.strict=true" in overrides


def test_posterior_mode_off_disables_conditioning_explicitly():
    overrides = _build_cli_set_overrides(_args(posterior_mode="off"))

    assert "posterior_conditioning.enabled=false" in overrides
    assert "posterior_conditioning.mode=off" in overrides


def test_sr_confidence_anchor_preset_is_sr_only_and_expands_to_graphagg_overrides():
    overrides = _build_cli_set_overrides(
        _args(confounding="spot_size", posterior_mode="cost", sr_refinement_preset="confidence_anchor")
    )

    assert "sc.sr_graph_agg_enabled=true" in overrides
    assert "sc.sr_graph_agg_low_conf_quantile=0.1" in overrides
    assert "sc.sr_graph_agg_anchor_high_conf_quantile=0.9" in overrides
    assert "sc.sr_graph_agg_conf_alpha_max=0.25" in overrides


def test_active_sr_posterior_mode_uses_profile_default_graphagg():
    overrides = _build_cli_set_overrides(_args(confounding="batch_effect", posterior_mode="reference"))

    assert "posterior_conditioning.enabled=true" in overrides
    assert "posterior_conditioning.mode=reference" in overrides


def test_active_sr_posterior_mode_rejects_explicit_graphagg_disable():
    with pytest.raises(ValueError, match="requires graph aggregation"):
        _build_cli_set_overrides(_args(confounding="batch_effect", posterior_mode="reference", sr_refinement_preset="none"))

    with pytest.raises(ValueError, match="requires graph aggregation"):
        _build_cli_set_overrides(
            _args(
                confounding="batch_effect",
                posterior_mode="cost",
                set_overrides=["sc.sr_graph_agg_enabled=false"],
            )
        )


def test_sr_refinement_preset_rejects_non_sr_confounding():
    with pytest.raises(ValueError, match="only valid for batch_effect and spot_size"):
        _build_cli_set_overrides(_args(confounding="gene_dropout", sr_refinement_preset="confidence_anchor"))


def test_high_level_overrides_conflicting_set_keys_are_rejected():
    with pytest.raises(ValueError, match="Conflicting high-level CLI option"):
        _build_cli_set_overrides(
            _args(
                posterior_mode="cost",
                set_overrides=["posterior_conditioning.mode=reference"],
            )
        )


def test_manual_graphagg_set_allows_sr_posterior_mode_without_preset():
    overrides = _build_cli_set_overrides(
        _args(
            confounding="spot_size",
            posterior_mode="cost",
            set_overrides=["sc.sr_graph_agg_enabled=true"],
        )
    )

    assert "posterior_conditioning.mode=cost" in overrides
    assert "sc.sr_graph_agg_enabled=true" in overrides
