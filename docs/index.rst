REVISE
======

REVISE (REconstruction via Vision-integrated Spatial Estimation) reconstructs
**Spatially-inferred Virtual Cells (SVCs)** from spatial transcriptomics data by
integrating ST measurements, histological images, and matched single-cell RNA-seq
references.

Resources:

- Package: `revise-svc on PyPI <https://pypi.org/project/revise-svc/>`_
- Code: `GitHub repository <https://github.com/wuys13/REVISE>`_
- Data and reproduced results: `Zenodo <https://zenodo.org/records/17705737>`_
- Documented package version: ``0.0.31``

.. list-table::
   :widths: 1 1 1
   :header-rows: 0
   :align: center

   * - .. image:: ../logo/REVISE.png
         :alt: REVISE logo
         :height: 220px
         :align: center
     - .. image:: ../logo/Sim2Real-ST.png
         :alt: Sim2Real-ST logo
         :height: 220px
         :align: center
     - .. image:: ../logo/SVC.png
         :alt: SVC logo
         :height: 220px
         :align: center


Two Modes
---------

.. list-table::
   :header-rows: 1
   :widths: 1 2 2 2

   * - Mode
     - Goal
     - Entry points
     - Primary outputs
   * - ``benchmark``
     - Reproduce Sim2Real-ST evaluations across six confounding factors.
     - ``benchmark_main.py``, ``benchmark_main.sh``,
       ``reproduce/benchmark/*.ipynb``.
     - ``metrics_normalized.csv`` with PCC, SSIM, MSE, and NRMSE.
   * - ``application``
     - Reconstruct SVCs and run downstream real-data analysis.
     - ``application_sp_SVC_recon.py``, ``application_sc_SVC_recon.py``,
       ``reproduce/case/*.ipynb``.
     - ``sp_SVC.h5ad``, ``sc_SVC_expr.h5ad``, ``sc_SVC_spatial.h5ad``,
       notebook figures.


Motivation
----------

Current ST technologies are limited by six key confounding factors that hinder
the reconstruction of biologically coherent single-cell units.

.. figure:: ../png/ST_limitations.png
   :alt: Current ST limitations
   :align: center

   Current ST limitations

- Spatially heterogeneous factors: image segmentation artifacts and bin-to-cell
  assignment errors.
- Spatially homogeneous factors: spot size, batch effect, gene panel limitation,
  and gene dropout.

REVISE addresses these limitations through a topology-aware hierarchical optimal
transport framework and generates two complementary SVC types:

- ``sp-SVC``: spatial refinement for hST platforms such as Visium HD.
- ``sc-SVC``: molecular completion and cell-state refinement for iST/sST
  platforms such as Xenium and Visium.

.. figure:: ../png/REVISE_overview.png
   :alt: Overview of the REVISE framework
   :align: center

   Overview of the REVISE framework


Architecture
------------

Modern execution flows through one public engine:

1. ``revise.framework.REVISEPipeline``
2. ``revise/revise.yaml`` profiles and runtime/io overrides
3. ``revise.recon.pipeline.UnifiedReconstructionPipeline``
4. backend strategy and plugin registries in ``revise/backend/``

``REVISEPipeline()`` uses the packaged ``revise.yaml`` by default. Passing
``config_path="revise/revise.yaml"`` remains supported for source-tree scripts
and README compatibility.

``UnifiedReconstructionPipeline`` owns the fixed lifecycle: input validation,
global anchoring, local unit preparation, graph construction, OT problem
construction, OT solving, expression update, SVC finalization, and optional
benchmark evaluation.

Legacy-style runner classes remain under ``revise/backend/runners/`` for
notebook compatibility and parity checks. New code should prefer
``REVISEPipeline`` or the root wrapper scripts. See :doc:`source/configuration`
for the current profile and routing surface.


Quick Start
-----------

Install the package:

.. code-block:: bash

   pip install revise-svc

Run a benchmark case:

.. code-block:: bash

   python benchmark_main.py \
     --cf segmentation \
     --raw_data_path raw_data/Sim2Real-ST \
     --sample_name P2CRC/cut_part1 \
     --task segmentation \
     --save_path output/benchmark

Run application sp-SVC reconstruction:

.. code-block:: bash

   python application_sp_SVC_recon.py \
     --raw_data_path raw_data/Real_application \
     --sample_name P1CRC \
     --st_file HD.h5ad \
     --sc_ref_file adata_sc_all_reanno.h5ad

Run application sc-SVC reconstruction:

.. code-block:: bash

   python application_sc_SVC_recon.py \
     --sample_name P2CRC \
     --data_type Xenium \
     --raw_data_path raw_data/Real_application \
     --sc_ref_file adata_sc_all_reanno.h5ad \
     --select_ct T

Use the Python API directly:

.. code-block:: python

   from revise.framework import REVISEPipeline

   pipeline = REVISEPipeline()
   svc = pipeline.run(
       profile="application_sc",
       runtime_overrides={"platform": "iST", "confounding": "segmentation"},
       io_overrides={
           "data_root": "raw_data/Real_application",
           "output_root": "output/sc_SVC_case",
           "sample_name": "P2CRC",
           "st_file": "Xenium.h5ad",
           "sc_ref_file": "adata_sc_all_reanno.h5ad",
           "patient_key": "Patient",
       },
       set_overrides=["sc.select_ct=T"],
   )


Applications
------------

.. figure:: ../png/SVC_applications.png
   :alt: Biological insights enabled by SVC reconstruction
   :align: center

   Biological insights enabled by SVC reconstruction

- ``sp-SVC`` recovers spatially resolved gene and pathway signals from Visium HD
  data and preserves local tissue architecture.
- ``sc-SVC`` reconstructs whole-transcriptome profiles for Xenium data and
  supports downstream cell-state, pathway, communication, and clinical analyses.


Validation
----------

Useful smoke checks before a release:

.. code-block:: bash

   python revise/validate_refactor.py
   python revise/validate_all_benchmarks.py --sample-size 800
   python revise/validate_full_regression.py --output-root results_unified/full_regression_latest
   cd docs && make html


.. toctree::
   :caption: General
   :maxdepth: 4
   :hidden:

   source/installation
   source/configuration
   source/api/index
   source/benchmark
   source/case
