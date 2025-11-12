"""Configuration file for the Sphinx documentation builder."""

from __future__ import annotations

import sys
from pathlib import Path
import os

# -- Path setup --------------------------------------------------------------

PROJECT_ROOT = Path(__file__).resolve().parents[2]
DOCS_SOURCE = Path(__file__).resolve().parent
API_OUTPUT = DOCS_SOURCE / "api"

sys.path.insert(0, str(PROJECT_ROOT))

import os
import sys
sys.path.insert(0, os.path.abspath('../..'))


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

autosummary_generate = True
autodoc_default_options = {"members": True, "undoc-members": False}

autodoc_mock_imports = [
    "scanpy", "anndata", "torch", "numpy", "scipy", "pandas",
    "squidpy", "skimage", "sklearn", "POT",
    "mkl", "sparse_dot_mkl",
]


# -- Options for HTML output -------------------------------------------------

html_theme = "sphinx_rtd_theme"
html_static_path = ["_static"]


# -- API doc automation ------------------------------------------------------
# Stub generation is handled manually via `sphinx-autogen`.
