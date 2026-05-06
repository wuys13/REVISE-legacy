API
===

The stable public entry point is ``REVISEPipeline``. It resolves
``revise/revise.yaml`` profiles, applies runtime and IO overrides, and routes
each run to the appropriate backend strategy.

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
        },
        set_overrides=["sc.select_ct=T"],
    )

Pipeline
~~~~~~~~

.. autosummary::
    :toctree: generated
    :nosignatures:

    revise.framework.REVISEPipeline
    revise.recon.context.PipelineContext
    revise.recon.pipeline.UnifiedReconstructionPipeline
    revise.svc.SVC

Configuration
~~~~~~~~~~~~~

``revise/revise.yaml`` is the external configuration and routing surface.
``revise.config.runner_conf`` contains internal runner contracts used by
backend adapters and compatibility notebooks.

.. autosummary::
    :toctree: generated
    :nosignatures:

    revise.config.runner_conf.ApplicationSpConf
    revise.config.runner_conf.ApplicationScConf
    revise.config.runner_conf.ApplicationScSrConf
    revise.config.runner_conf.BenchmarkSrConf
    revise.config.runner_conf.BenchmarkSegConf
    revise.config.runner_conf.BenchmarkImputeConf

Backend Compatibility Runners
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

These classes are kept for notebooks, parity checks, and low-level debugging.
New application and benchmark code should prefer ``REVISEPipeline`` or the
root wrapper scripts.

.. autosummary::
    :toctree: generated
    :nosignatures:

    revise.backend.runners.sp_svc_application.SpSVC
    revise.backend.runners.sc_svc_application.ScSVC
    revise.backend.runners.sc_svc_sr_application.ScSVCSr
    revise.backend.runners.sp_svc_benchmark.SpSVC
    revise.backend.runners.sc_svc_sr_benchmark.ScSVCSr
    revise.backend.runners.sc_svc_impute_benchmark.ScSVCImpute

