API
===

Import revise core modules as below light::

    from revise.application import SpSVC, ScSVC
    from revise.benchmark import SpSVC, ScSVCSr, ScSVCImpute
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


.. autosummary::
    :toctree: generated
    :nosignatures:



.. toctree::
   :caption: API
   :maxdepth: 2

   application/index
   benchmark/index
   conf/index
