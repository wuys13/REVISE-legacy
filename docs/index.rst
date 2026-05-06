REVISE
======

REVISE (REconstruction via Vision-integrated Spatial Estimation) is a unified
framework for reconstructing **Spatially-inferred Virtual Cells (SVCs)** by
integrating spatial transcriptomics (ST) data, histological imaging, and
matched single-cell RNA-seq references.

Visit our `documentation <https://revise-svc.readthedocs.io/en/latest/>`_ for
installation, tutorials, examples and more. Download Sim2Real-ST benchmark,
generated results and real application data from
`Zenodo <https://zenodo.org/records/17705737>`_ and place them in
``raw_data`` to reproduce our results.

Logo Assets
-----------

.. list-table::
   :widths: 1 1 1
   :header-rows: 0
   :align: center

   * - .. image:: ../logo/REVISE.png
         :alt: REVISE logo
         :height: 240px
         :align: center
     - .. image:: ../logo/Sim2Real-ST.png
         :alt: Sim2Real-ST logo
         :height: 240px
         :align: center
     - .. image:: ../logo/SVC.png
         :alt: SVC logo
         :height: 240px
         :align: center

REVISE reconstructs Spatially-inferred Virtual Cell (SVC) via
vision-integrated optimal transport. Simulation-to-Real Spatial
Transcriptomics (Sim2Real-ST) benchmark provides a comprehensive, unified
benchmark spanning six confounding factors across three types of ST platforms.


Motivation
----------

Current ST technologies are limited by six key **confounding factors (CFs)**
that hinder the reconstruction of biologically coherent single-cell units:

.. figure:: ../png/ST_limitations.png
   :alt: Current ST limitations
   :align: center

   Current ST limitations

- **Spatially heterogeneous CFs**: image segmentation artifacts,
  bin-to-cell assignment errors
- **Spatially homogeneous CFs**: spot size, batch effects, gene panel
  limitations, gene dropout

REVISE addresses these limitations through a **topology-aware hierarchical
optimal transport (OT)** framework, generating two complementary types of
virtual cells:

- **sp-SVC**: leverages spatial priors to correct spatially heterogeneous CFs
  and preserve local tissue architecture
- **sc-SVC**: integrates scRNA-seq references to restore transcriptome-wide
  coverage and correct dropout

.. figure:: ../png/REVISE_overview.png
   :alt: Overview of the REVISE framework
   :align: center

   Overview of the REVISE framework


Highlights
----------

- **Unified framework**: Handles six CFs across three ST platforms
  (sST, iST, hST).
- **Dual SVC modes**: sp-SVC for spatial refinement, sc-SVC for molecular
  completeness.
- **Benchmark module**: Reproducible evaluation pipelines for simulated or
  public datasets.
- **Application module**: Annotation, reconstruction, and downstream analyses
  for real ST data.


SVC Applications
----------------

.. figure:: ../png/SVC_applications.png
   :alt: Biological insights enabled by SVC reconstruction
   :align: center

   Biological insights enabled by SVC reconstruction

sp-SVC Applications
~~~~~~~~~~~~~~~~~~~

- Recovers spatially resolved gene and pathway signals from Visium HD data.
- Identifies localized transcriptional programs (e.g., EMT at tumor
  leading edge).
- Enhances spatial autocorrelation and clustering coherence.

sc-SVC Applications
~~~~~~~~~~~~~~~~~~~

- Reconstructs whole-transcriptome profiles for Xenium data.
- Defines fine-grained immune subtypes (T cells, TAMs, CAFs).
- Reveals spatially organized cell-cell communication and clinical
  associations.


Quick Start
-----------

Install the Python package via pip:

.. code-block:: bash

   pip install revise-svc

REVISE now uses a unified configuration-driven entry point. For Python usage,
import ``REVISEPipeline``; for reproducible runs, use the root wrapper scripts.

.. code-block:: python

   from revise.framework import REVISEPipeline

   pipeline = REVISEPipeline(config_path="revise/revise.yaml")

The two supported run modes are application and benchmark. Application runs
reconstruct SVC outputs for real ST data with ``application_sp_SVC_recon.py``
or ``application_sc_SVC_recon.py``. Benchmark runs use ``benchmark_main.py``
for Sim2Real-ST cases and write PCC, SSIM, and MSE to
``metrics_normalized.csv``.


Example
-------

Run benchmark settings. Make sure you have downloaded the Sim2Real-ST
benchmark datasets from Zenodo:

.. code-block:: bash

   python benchmark_main.py \
     --cf segmentation \
     --raw_data_path raw_data/Sim2Real-ST \
     --sample_name P2CRC/cut_part1 \
     --task segmentation \
     --save_path output/benchmark

The ``--cf`` argument supports ``segmentation``, ``bin2cell``,
``batch_effect``, ``spot_size``, ``gene_panel``, and ``gene_dropout``.

Equivalent Python usage:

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

Run application settings:

.. code-block:: bash

   python application_sp_SVC_recon.py \
     --raw_data_path raw_data/Real_application \
     --sample_name P1CRC \
     --st_file HD.h5ad \
     --sc_ref_file adata_sc_all_reanno.h5ad \
     --save_path output/sp_SVC_case

.. code-block:: bash

   python application_sc_SVC_recon.py \
     --sample_name P2CRC \
     --data_type Xenium \
     --raw_data_path raw_data/Real_application \
     --sc_ref_file adata_sc_all_reanno.h5ad \
     --select_ct T \
     --save_path output/sc_SVC_case

Equivalent Python usage:

.. code-block:: python

   from revise.framework import REVISEPipeline

   pipeline = REVISEPipeline(config_path="revise/revise.yaml")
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


Reproducibility
---------------

Reproduce Sim2Real-ST benchmark results with the provided scripts:

.. code-block:: bash

   # for bin2cell
   bash ./reproduce/benchmark/benchmark_bin2cell.sh

   # for batch effect
   bash ./reproduce/benchmark/benchmark_batch_effect.sh

   ...

Or use the merged script:

.. code-block:: bash

   bash benchmark_main.sh


Repository Layout
-----------------

- ``revise/framework.py``: public ``REVISEPipeline`` entry point.
- ``revise/revise.yaml``: unified routing and default configuration.
- ``revise/recon/``: pipeline context and lifecycle orchestration.
- ``revise/backend/``: strategy adapters, registries, kernels, and low-level ops.
- ``revise/config/``: config loader and internal runner configuration contracts.
- ``revise/analysis/``: reusable benchmark and application analysis helpers.

``REVISEPipeline.run()`` resolves a profile plus runtime and IO overrides, then
routes to the correct backend strategy. The package keeps legacy-style runner
classes under ``revise/backend/runners/`` for compatibility with notebooks and
parity checks, but new code should prefer ``REVISEPipeline`` or the root wrapper
scripts.

.. figure:: ../png/revise-svc.png
   :alt: REVISE Workflow
   :align: center

   REVISE Workflow


License
-------

REVISE is released under the MIT License (see ``LICENSE``).


.. toctree::
    :caption: General
    :maxdepth: 4
    :hidden:

    source/installation
    source/api/index
    source/benchmark
    source/case
