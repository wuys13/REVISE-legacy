API
===

Import REVISE service classes as::

    from revise.application import SpSVC, ScSVC

Core Services
~~~~~~~~~~~~~

.. autosummary::
    :toctree: generated

    revise.base_svc.BaseSVC
    revise.base_svc_anchor.BaseSVCAnchor
    revise.application.application_svc.ApplicationSVC
    revise.application.sp_svc.SpSVC
    revise.application.sc_svc.ScSVC

Benchmark Pipelines
~~~~~~~~~~~~~~~~~~~

.. autosummary::
    :toctree: generated

    revise.benchmark.benchmark_svc.BenchmarkSVC
    revise.benchmark.sp_svc.SpSVC
    revise.benchmark.sc_svc_sr.ScSVCSr
    revise.benchmark.sc_svc_impute.ScSVCImpute

Method
~~~~~~~~~~~~~~

.. autosummary::
    :toctree: generated

    revise.methods.base_method.BaseMethod
    revise.methods.global_anchoring.Annotate
    revise.methods.spot_sr.SpotSr
    revise.methods.gene_impute.GeneImpute
    revise.methods.gene_uncertainty.GeneUncertainty
    revise.methods.graph_aggregate.GraphAggregate
    revise.methods.graph_cluster.GraphCluster
    revise.methods.seg_evaluate.SegEvaluate

Tools
~~~~~

Metric
^^^^^^^

.. autosummary::
    :toctree: generated

    revise.tools.metric.compute_metric
    revise.tools.metric.compute_clustering_metrics
    revise.tools.metric.normalize_data

Coefficients
^^^^^^^^^^^^^^^^^^^^

.. autosummary::
    :toctree: generated

    revise.tools.coefficients.compute_autocorr_metrics
    revise.tools.coefficients.get_spatial_score
    revise.tools.coefficients.get_weighted_align_score

Distance
^^^^^^^^^^^^^^^^^^

.. autosummary::
    :toctree: generated

    revise.tools.distance.bhattacharyya_distance
    revise.tools.distance.bhattacharyya_coefficient
    revise.tools.distance.get_sum
    revise.tools.distance.row_scale

Topology
^^^^^^^^^^^^^^^^

.. autosummary::
    :toctree: generated

    revise.tools.topology.get_adjacency_graph

Metadata
^^^^^^^^^^^^^^^^

.. autosummary::
    :toctree: generated

    revise.tools.meta.construct_sc_ref
    revise.tools.meta.get_sc_obs
    revise.tools.meta.get_true_cell_type
    revise.tools.meta.get_subcluster
    revise.tools.meta.merge_subcluster
    revise.tools.meta.get_prune_adata

Shaver
^^^^^^^^^^^^^

.. autosummary::
    :toctree: generated

    revise.tools.shaver.trim_sp_adata
    revise.tools.shaver.get_prune_adata
    revise.tools.shaver.get_max_expr_celltypes
    revise.tools.shaver.calculate_celltype_differential_expression
    revise.tools.shaver.identify_low_expr_genes
    revise.tools.shaver.apply_percentile_threshold
    revise.tools.shaver.trim_spatial_genes

Log
^^^^^^^

.. autosummary::
    :toctree: generated

    revise.tools.log.Logger
    revise.tools.log.ensure_logger

Configuration
~~~~~~~~~~~~~

.. autosummary::
    :toctree: generated

    revise.conf.base_conf.BaseConf
    revise.conf.application_sp_conf.ApplicationSpConf
    revise.conf.application_sc_conf.ApplicationScConf
    revise.conf.benchmark_sr_conf.BenchmarkDecConf
    revise.conf.benchmark_impute_conf.BenchmarkImputeConf
    revise.conf.benchmark_seg_conf.BenchmarkSegConf

Class Diagram
~~~~~~~~~~~~~

.. figure:: ./classes_revise.svg
   :align: center
   :alt: REVISE class relationships

   High-level overview of the REVISE classes.
