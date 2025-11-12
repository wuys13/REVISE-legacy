"""Configuration file for the Sphinx documentation builder."""

from __future__ import annotations

import os
import sys
from pathlib import Path

# -- Path setup --------------------------------------------------------------

PROJECT_ROOT = Path(__file__).resolve().parents[2]
DOCS_SOURCE = Path(__file__).resolve().parent
API_OUTPUT = DOCS_SOURCE / "api"

if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

# Ensure the repository root is discoverable even if the build is executed
# from outside docs/source (e.g., Read the Docs).
project_root_relative = os.path.abspath(os.path.join(os.path.dirname(__file__), "../.."))
if project_root_relative not in sys.path:
    sys.path.insert(0, project_root_relative)


# -- Project information -----------------------------------------------------

project = "revise-svc"
copyright = "2025, Yushuai Wu and Yifeng Jiao"
author = "Yushuai Wu and Yifeng Jiao"


# -- General configuration ---------------------------------------------------

extensions = [
    "sphinx.ext.autodoc",
    "sphinx.ext.napoleon",
    "sphinx.ext.autosummary",
    "sphinx.ext.viewcode",
    "sphinx_autodoc_typehints",
    "myst_parser",
]

templates_path = ["_templates"]
exclude_patterns: list[str] = []

autodoc_mock_imports = [
    "scanpy", "anndata", "torch", "numpy", "scipy", "pandas",
    "squidpy", "skimage", "sklearn", "POT",
    "mkl", "sparse_dot_mkl",
]

if os.environ.get("READTHEDOCS", ""):
    # Autosummary runs before autodoc sets up its import mocks, so we inject
    # lightweight MagicMock replacements proactively to avoid import errors.
    from unittest.mock import MagicMock

    class _MockModule(MagicMock):
        @classmethod
        def __getattr__(cls, name):
            return MagicMock()

    for module_name in autodoc_mock_imports:
        if module_name not in sys.modules:
            sys.modules[module_name] = _MockModule()


autosummary_generate = True
autodoc_default_options = {"members": True, "undoc-members": False}

# -- Options for HTML output -------------------------------------------------

html_theme = "sphinx_rtd_theme"
html_static_path = ["_static"]


# -- API doc automation ------------------------------------------------------
# Stub generation is handled manually via `sphinx-autogen`.
