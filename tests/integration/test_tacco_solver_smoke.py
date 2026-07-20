from __future__ import annotations

import importlib.metadata
import logging
from types import SimpleNamespace

import numpy as np
import pandas as pd
from anndata import AnnData


def _inputs():
    target = AnnData(
        X=np.array([[3.0, 1.0], [1.0, 3.0]]),
        obs=pd.DataFrame(index=["spot1", "spot2"]),
        var=pd.DataFrame(index=["g1", "g2"]),
    )
    reference = AnnData(
        X=np.array([[4.0, 0.0], [0.0, 4.0], [3.0, 1.0], [1.0, 3.0]]),
        obs=pd.DataFrame(
            {"Level1": ["A", "B", "A", "B"]},
            index=["cell1", "cell2", "cell3", "cell4"],
        ),
        var=pd.DataFrame(index=["g1", "g2"]),
    )
    return target, reference


def test_real_tacco_050_completes_global_and_local_smoke():
    from revise.backend.ops.tacco_runtime import require_tacco

    require_tacco()
    from revise.backend.kernels.global_anchoring import GlobalAnchoringKernel
    from revise.backend.ops.local_ot import solve_local_ot

    assert importlib.metadata.version("tacco") == "0.5.0"
    target, reference = _inputs()
    global_events = []
    config = SimpleNamespace(
        annotate_mode="tacco",
        cell_type_col="Level1",
        confidence_col="Confidence",
        unknown_key="Unknown",
        ot_event_callback=lambda *event: global_events.append(event),
    )

    annotated = GlobalAnchoringKernel(config, logging.getLogger("tacco-smoke")).run(
        target, reference
    )
    local_events = []
    coupling = solve_local_ot(
        [0.5, 0.5],
        [0.5, 0.5],
        [[0.0, 1.0], [1.0, 0.0]],
        method="tacco",
        event_callback=lambda *event: local_events.append(event),
    )

    assert annotated.obsm["Level1"].shape == (2, 2)
    assert coupling.shape == (2, 2)
    assert global_events == [
        ("ga", "tacco", "attempted"),
        ("ga", "tacco", "completed"),
    ]
    assert local_events == [
        ("lr", "tacco", "attempted"),
        ("lr", "tacco", "completed"),
    ]
