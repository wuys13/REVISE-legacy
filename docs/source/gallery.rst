Historical Notebook Gallery
===========================

These pages expose the repository's existing executed application notebooks for
preservation review. They are historical paper-reproduction material, not
candidate scientific-validation evidence.

Preservation status
-------------------

The source notebooks still contain outputs and are currently linked into the
Sphinx tree. They will not be stripped or replaced until a checksummed external
gallery bundle has a durable locator and has been read back byte-for-byte. That
work belongs to the separate gallery-preservation gate.

``nbformat==5.10.4`` emits ``MissingIDFieldWarning`` for cells in these
historical notebooks. This is approved U18 debt: Sphinx warnings remain errors,
the notebook parser version is pinned, and U11 does not normalize or otherwise
change notebook bytes before durable gallery preservation.

The official external archive identity, dataset terms, and final notebook
locator are pending owner confirmation. The legacy audit observed records
``17607778`` and ``17705737`` in different historical surfaces; neither is
endorsed here as the candidate's official data or gallery identity. Real-data
inputs are not downloaded by the documentation build.

Interpretation boundary
-----------------------

Rendered figures show what the historical notebooks contain. Their presence
does not prove that version ``0.1.0rc1`` reproduced the analysis, that inputs
match an official release dataset, or that a displayed downstream pattern is
biologically validated. Use the current CLI and provenance contracts for new
runs, and wait for the preserved external bundle before citing this gallery as
release evidence.

Notebook pages
--------------

.. toctree::
   :maxdepth: 1

   hST application notebook <../case/sp_SVC_case>
   iST T-cell notebook <../case/sc_SVC_case_T>
   iST Monocyte notebook <../case/sc_SVC_case_Monocyte>
   iST Fibroblast notebook <../case/sc_SVC_case_Fibroblast>
   sST mouse-brain notebook <../case/sc_SVC_case_Visium_mouse_brain>
