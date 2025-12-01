API
===

If you want to use REVISE for a real ST application, please import these class::

    # sp-SVC, usually for hST platforms (e.g., Visium HD)
    from revise.application import SpSVC
    # sc-SVC, usually for iST platforms (e.g., Xenium) and sST platforms (e.g., Visium)
    from revise.application import ScSVC

If you want to use REVISE for benchmark (such as in our Sim2Real-ST benchmark setting), please import these class::

    # For two spa-hetero CFs: segmentation error and bin2cell
    from revise.benchmark import SpSVC
    # For two spa-homo CFs: spot size and batch effect
    from revise.benchmark import ScSVCSr
    # For two spa-homo CFs: gene panel limitation and dropout
    from revise.benchmark import ScSVCImpute

Conf implementations mirror the SVCs one-to-one both in application and benchmark::

    from revise.conf import (
        ApplicationSpConf,
        ApplicationScConf,
        BenchmarkSrConf,
        BenchmarkSegConf,
        BenchmarkImputeConf,
    )

Application
~~~~~~~~~~~

.. autosummary::
    :toctree: generated
    :nosignatures:

    revise.application.SpSVC
    revise.application.ScSVC

Benchmark
~~~~~~~~~

.. autosummary::
    :toctree: generated
    :nosignatures:

    revise.benchmark.SpSVC
    revise.benchmark.ScSVCSr
    revise.benchmark.ScSVCImpute

Conf
~~~~~~~~~~~~~

.. autosummary::
    :toctree: generated
    :nosignatures:

    revise.conf.ApplicationSpConf
    revise.conf.ApplicationScConf
    revise.conf.BenchmarkSrConf
    revise.conf.BenchmarkSegConf
    revise.conf.BenchmarkImputeConf

.. toctree::
   :caption: API
   :maxdepth: 2

   application/index
   benchmark/index
   conf/index
