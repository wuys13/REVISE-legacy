"""Configuration file for the Sphinx documentation builder."""

from __future__ import annotations

import os
import sys
from pathlib import Path

# -- Path setup --------------------------------------------------------------

PROJECT_ROOT = Path(__file__).resolve().parents[2]
DOCS_SOURCE = Path(__file__).resolve().parent
API_OUTPUT = DOCS_SOURCE / "api"

sys.path.insert(0, str(PROJECT_ROOT))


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
    "mkl",
]


# -- Options for HTML output -------------------------------------------------

html_theme = "sphinx_rtd_theme"
html_static_path = ["_static"]


# -- API doc automation ------------------------------------------------------

def run_apidoc(app) -> None:
    """Generate the API `.rst` files every time Sphinx builds."""

    try:
        from sphinx.ext import apidoc
    except ImportError:  # pragma: no cover - sphinx should always provide this
        return

    package_dir = PROJECT_ROOT / "revise"
    if not package_dir.exists():
        return

    API_OUTPUT.mkdir(parents=True, exist_ok=True)
    apidoc.main(
        [
            "-f",
            "-o",
            str(API_OUTPUT),
            str(package_dir),
        ]
    )


def setup(app):
    app.connect("builder-inited", run_apidoc)
