Application Mode
================

Application mode reconstructs SVCs for real spatial transcriptomics datasets and
then uses notebooks for downstream biological analysis.


sp-SVC Application
------------------

Use sp-SVC for hST data such as Visium HD, where spatial refinement and
bin-to-cell correction are the primary goal.

.. code-block:: bash

   python application_sp_SVC_recon.py \
     --raw_data_path raw_data/Real_application \
     --sample_name P1CRC \
     --st_file HD.h5ad \
     --sc_ref_file adata_sc_all_reanno.h5ad

The wrapper defaults to ``output/sp_SVC_case`` and publishes a notebook-friendly
copy at:

.. code-block:: text

   output/sp_SVC_case/<sample_name>/sp_SVC.h5ad


sc-SVC Application
------------------

Use sc-SVC for iST data such as Xenium, where matched scRNA-seq references are
used to refine selected cell types and restore molecular completeness.

.. code-block:: bash

   python application_sc_SVC_recon.py \
     --sample_name P2CRC \
     --data_type Xenium \
     --raw_data_path raw_data/Real_application \
     --sc_ref_file adata_sc_all_reanno.h5ad \
     --select_ct T

The wrapper defaults to ``output/sc_SVC_case`` and publishes notebook-friendly
copies at:

.. code-block:: text

   output/sc_SVC_case/<sample_name>_<data_type>/<select_ct>/sc_SVC_expr.h5ad
   output/sc_SVC_case/<sample_name>_<data_type>/<select_ct>/sc_SVC_spatial.h5ad

The reconstruction notebooks under ``reproduce/case`` build these files for the
paper cell-type cases. The analysis notebooks read the published output layout
and produce downstream figures for cell states, pathway activity, spatial
patterns, and communication analyses.


Case Notebooks
--------------

.. toctree::
   :maxdepth: 1

   sp-SVC <../case/sp_SVC_case>
   sc-SVC T <../case/sc_SVC_case_T>
   sc-SVC Monocyte <../case/sc_SVC_case_Monocyte>
   sc-SVC Fibroblast <../case/sc_SVC_case_Fibroblast>

Additional maintained notebooks:

- ``application_sc_SVC_analysis_case.ipynb``: compact sc-SVC analysis example.
- ``sc_SVC_case_Visium.ipynb``: sc-SVC Visium case.
- ``SMI/CosMx-SMI-REVISE_spSVC.ipynb``: CosMx SMI sp-SVC case.
