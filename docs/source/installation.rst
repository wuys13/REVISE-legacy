Installation
============

Stable Release
--------------

Install the latest release from PyPI:

.. code-block:: bash

   pip install revise-svc

Optional annotation support installs ``tacco``:

.. code-block:: bash

   pip install "revise-svc[annotation]"


Development Install
-------------------

Clone the repository and install with development tooling:

.. code-block:: bash

   git clone https://github.com/wuys13/REVISE.git
   cd REVISE
   pip install -e ".[dev]"

Useful development checks:

.. code-block:: bash

   ruff check revise/
   black revise/
   python revise/validate_refactor.py


Data Layout
-----------

Download Sim2Real-ST benchmark data, generated results, and real application
data from `Zenodo <https://zenodo.org/records/17705737>`_. Place downloaded
inputs under ``raw_data/``:

.. code-block:: text

   raw_data/
   ├── Sim2Real-ST/
   │   ├── segmentation/
   │   ├── bin2cell/
   │   ├── batch_effect/
   │   ├── spot_size/
   │   ├── gene_panel/
   │   └── gene_dropout/
   └── Real_application/

Generated outputs should go under ``output/`` or ``results_unified/``. These
directories are intentionally ignored by Git.
