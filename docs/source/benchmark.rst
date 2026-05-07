Benchmark Mode
==============

Benchmark mode reproduces Sim2Real-ST evaluations. It compares reconstructed
SVCs against ground-truth SVCs and writes per-gene metrics to
``metrics_normalized.csv``. The main paper-facing metrics are PCC, SSIM, and
MSE; NRMSE is retained in the CSV for compatibility with earlier reports.


Supported Confounding Factors
-----------------------------

.. list-table::
   :header-rows: 1
   :widths: 1 2 2

   * - ``--cf``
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
     --cf segmentation \
     --raw_data_path raw_data/Sim2Real-ST \
     --sample_name P2CRC/cut_part1 \
     --task segmentation \
     --save_path output/benchmark

Run all supported confounding-factor families for one or more sample parts:

.. code-block:: bash

   SAMPLE_PARTS="part1 part2 part3" bash benchmark_main.sh

``benchmark_main.sh`` writes launcher logs under ``0_records/`` and defaults to
``results_unified/benchmark_runs/<timestamp>`` unless ``SAVE_PATH`` is set.


Python API
----------

.. code-block:: python

   from revise.framework import REVISEPipeline

   pipeline = REVISEPipeline(config_path="revise/revise.yaml")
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

The imputation notebook is maintained in ``reproduce/benchmark`` as
``imputation_benchmark.ipynb``.
