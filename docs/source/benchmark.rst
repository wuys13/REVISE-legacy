Benchmark Mode
==============

Benchmark mode reproduces Sim2Real-ST evaluations. It compares reconstructed
SVCs against ground-truth SVCs and writes per-gene metrics under ``metrics/``.
For compatibility with earlier notebooks, each run also writes
``metrics_normalized.csv`` for the route's primary output. The main
paper-facing metrics are PCC, SSIM, and MSE; NRMSE is retained in the CSV for
compatibility with earlier reports.

Biology-facing guardrail metrics are available as a post-reconstruction
evaluation layer rather than a required reconstruction stage. After any raw or
reconstructed ``.h5ad`` has been produced, run
``scripts/compute_biological_metrics.py`` to compute conditional Moran's I
metrics (``MISC`` within same cell types and ``MIDC`` across different cell
types), local label entropy for over-smoothing diagnostics, ASW for identity
separability, optional ARI/NMI when reference and predicted labels are both
available, and optional TMP/MER marker specificity scores.

Use benchmark mode when you want to evaluate reconstruction behavior under a
controlled confounding factor. Use :doc:`case` instead when you want to run
REVISE on real application data without ground-truth SVCs.

At a Glance
-----------

.. list-table::
   :header-rows: 1
   :widths: 1 2

   * - Need
     - Where it is configured
   * - Input data
     - ``--data-root``, optional ``--dataset-task``, and ``--sample-name`` in
       ``benchmark_main.py``.
   * - Confounding family
     - ``--confounding`` maps to one of the benchmark profiles in
       ``revise/revise.yaml``.
   * - Ground truth
     - Resolved from the Sim2Real-ST data layout and ``io.gt_svc_file``.
   * - Output metrics
     - Keyed files under ``metrics/`` plus primary-output
       ``metrics_normalized.csv`` under the resolved route/case directory.


Supported Confounding Factors
-----------------------------

.. list-table::
   :header-rows: 1
   :widths: 1 2 2

   * - ``--confounding``
     - Profile
     - Notes
   * - ``segmentation``
     - ``benchmark_seg``
     - sp-SVC benchmark over segmentation methods ``seg_1`` to ``seg_4``.
   * - ``bin2cell``
     - ``benchmark_bin2cell``
     - sp-SVC benchmark for bin-to-cell assignment.
   * - ``batch_effect``
     - ``benchmark_sr_batch``
     - sc-SVC super-resolution benchmark across batch-reference settings.
   * - ``spot_size``
     - ``benchmark_sr_spot_size``
     - sc-SVC super-resolution benchmark across spot sizes.
   * - ``gene_panel``
     - ``benchmark_impute_panel``
     - sc-SVC imputation benchmark for limited gene panels.
   * - ``gene_dropout``
     - ``benchmark_impute_dropout``
     - sc-SVC imputation benchmark for dropout.


Command-Line Usage
------------------

Run one confounding-factor family:

.. code-block:: bash

   python benchmark_main.py \
     --confounding segmentation \
     --data-root raw_data/Sim2Real-ST \
     --sample-name P2CRC/cut_part1 \
     --dataset-task segmentation \
     --output-root output/benchmark

Compute biology-facing metrics for a produced H5AD:

.. code-block:: bash

   python scripts/compute_biological_metrics.py \
     --input-h5ad output/benchmark/P2CRC/cut_part1/sp_SVC.h5ad \
     --output-dir output/benchmark/P2CRC/cut_part1/biological_metrics \
     --label-col Level1 \
     --true-label-col true_cell_type \
     --pred-label-col predicted_cell_type \
     --marker-yaml /path/to/markers.yaml

The script writes ``conditional_moran.csv``,
``conditional_moran_summary.csv``, ``local_label_entropy.csv``,
``local_label_entropy_summary.csv``, and ``identity_metrics.csv``. The identity
file always contains ASW and also contains ARI/NMI when ``--true-label-col`` and
``--pred-label-col`` are supplied. When marker genes are supplied, the script
also writes ``tmp_mer.csv`` plus ``tmp_mer_macro.csv``.

``--seed-scope`` controls reproducibility granularity. The default
``process`` seeds once for the full script to preserve wrapper parity, while
``run`` resets the seed for each individual case.

Posterior-conditioned OT is exposed as a route-independent runtime overlay,
not as a separate benchmark profile. The benchmark default is
``--posterior-mode cost``. Use ``--posterior-mode off`` or
``--posterior-mode reference`` to run controlled ablations while keeping the
selected confounding profile fixed:

.. code-block:: bash

   python benchmark_main.py \
     --confounding gene_panel \
     --data-root raw_data/Sim2Real-ST \
     --sample-name P2CRC/cut_part1 \
     --dataset-task gene_panel \
     --posterior-mode reference \
     --posterior-strict

For SR routes (``batch_effect`` and ``spot_size``), posterior conditioning acts
on the graph-aggregation OT refinement; the raw SR allocation remains fixed
across posterior modes. The SR benchmark profiles enable the confidence-anchor
graph refinement by default so the default ``cost`` mode has the same active
posterior-conditioned local-OT path as the other benchmark families. When
comparing posterior modes, keep the same SR refinement settings across
``off``, ``cost``, and ``reference`` runs:

.. code-block:: bash

   python benchmark_main.py \
     --confounding spot_size \
     --data-root raw_data/Sim2Real-ST \
     --sample-name P2CRC/cut_part1 \
     --dataset-task spot_size \
     --posterior-mode cost \
     --posterior-strict

Run all supported confounding-factor families for one or more sample parts:

.. code-block:: bash

   SAMPLE_PARTS="part1 part2 part3" bash benchmark_main.sh

``benchmark_main.sh`` writes launcher logs under ``0_records/`` and defaults to
``results_unified/benchmark_runs/<timestamp>`` unless ``SAVE_PATH`` is set.
By default, it runs ``P2CRC/cut_part1`` only. Set ``SAMPLE_PARTS`` when you
need the complete ``part1``/``part2``/``part3`` benchmark set.

The focused launchers under ``reproduce/benchmark/benchmark_*.sh`` use the same
``benchmark_main.py`` entry point and accept the same runtime environment:

.. code-block:: bash

   export RAW_DATA_PATH=raw_data/Sim2Real-ST
   export SAMPLE_PATIENT=P2CRC
   export SAMPLE_PARTS="part1 part2 part3"
   export CONFIG_PATH=revise/revise.yaml
   export SAVE_PATH=results_unified/benchmark_runs/sim2real_all

   bash benchmark_main.sh

To run the six focused launchers instead, keep the same environment and call
the task-specific scripts:

.. code-block:: bash

   bash reproduce/benchmark/benchmark_segmentation.sh
   bash reproduce/benchmark/benchmark_bin2cell.sh
   bash reproduce/benchmark/benchmark_batch_effect.sh
   bash reproduce/benchmark/benchmark_spot_size.sh
   bash reproduce/benchmark/benchmark_gene_panel.sh
   bash reproduce/benchmark/benchmark_gene_dropout.sh

With the same ``SAVE_PATH`` and sample settings, the six focused launchers
produce the same metrics tree as ``benchmark_main.sh``. The difference is only
orchestration: ``benchmark_main.sh`` starts every supported confounding family,
while each focused launcher starts one family.

Benchmark outputs are organized by task, sample, route, and case leaf. Each
completed case writes provenance files and, when evaluation is enabled,
keyed metrics plus a primary-output compatibility metric.

.. code-block:: text

   <save_path>/<task>/<sample_name>/<route>/<case>/
   ├── merged_config.json
   ├── provenance.json
   ├── metrics_normalized.csv
   ├── metrics/
   │   └── <output_key>_metrics_normalized.csv
   └── *.h5ad

Before comparing cases, inspect ``merged_config.json`` and ``provenance.json``
to confirm the route, primary output, seed, input fingerprints, and stage trace.


Python API
----------

.. code-block:: python

   from revise.framework import REVISEPipeline

   pipeline = REVISEPipeline()
   svc = pipeline.run(
       profile="benchmark_seg",
       runtime_overrides={"platform": "sim2real", "confounding": "segmentation"},
       io_overrides={
           "data_root": "raw_data/Sim2Real-ST/segmentation",
           "output_root": "output/benchmark",
           "sample_name": "P2CRC/cut_part1",
           "st_file": "xenium_spot.h5ad",
           "gt_svc_file": "selected_xenium.h5ad",
           "sc_ref_file": "real_sc_ref.h5ad",
           "seg_method": "seg_1",
       },
   )


Benchmark Notebooks
-------------------

.. toctree::
   :maxdepth: 1

   segmentation benchmark <../benchmark/seg_benchmark>
   spot size benchmark <../benchmark/spot_benchmark>
   batch effect benchmark <../benchmark/batch_benchmark>
   imputation benchmark <../benchmark/imputation_benchmark>
