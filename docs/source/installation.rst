Installation
============

Stable release
--------------

Install the latest release from PyPI:

.. code-block:: bash

    pip install revise-svc

Development install
-------------------

Clone the repository and install with editable extras to get test and lint tooling:

.. code-block:: bash

    git clone https://github.com/wuys13/REVISE.git
    cd REVISE
    pip install -e ".[dev]"

Documentation build
-------------------

To build the Sphinx documentation locally, install the documentation requirements and run ``make html``:

.. code-block:: bash

    pip install -r docs/requirements.txt
    (cd docs && make html)

The generated HTML files will be located under ``docs/build/html``.
