"""Configuration file for the Sphinx documentation builder."""

from __future__ import annotations

import os
import sys
from pathlib import Path

# -- Path setup --------------------------------------------------------------

# Use the repository root so that `import revise` works when building locally.
# The previous value climbed two directories up, escaping the repo and
# breaking imports from the current `revise` package.
PROJECT_ROOT = Path(__file__).resolve().parents[1]
DOCS_SOURCE = Path(__file__).resolve().parent
API_OUTPUT = DOCS_SOURCE / "api"

if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))


# -- Project information -----------------------------------------------------

project = "revise-svc"
copyright = "2025-2026, Yushuai Wu and Yifeng Jiao"
author = "Yushuai Wu and Yifeng Jiao"
version_namespace: dict[str, str] = {}
exec((PROJECT_ROOT / "revise" / "_version.py").read_text(), version_namespace)
version = version_namespace["__version__"]
release = version


# -- General configuration ---------------------------------------------------

extensions = [
    "sphinx.ext.autodoc",
    "sphinx.ext.napoleon",
    "sphinx.ext.autosummary",
    "sphinx.ext.viewcode",
    "myst_parser",
    "nbsphinx",
]

templates_path = ["source/_templates"] if (DOCS_SOURCE / "source" / "_templates").exists() else []
exclude_patterns: list[str] = [
    "_build",
    "Thumbs.db",
    ".DS_Store",
    # Ignore stale local copies from the pre-unified API layout. Current
    # autosummary pages are generated from source/api/index.rst during build.
    "source/api/generated/revise.application.*",
    "source/api/generated/revise.benchmark.*",
    "source/api/generated/revise.conf.*",
]

autodoc_mock_imports = [
    "anndata",
    "gseapy",
    "igraph",
    "leidenalg",
    "matplotlib",
    "matplotlib.pyplot",
    "mkl",
    "networkx",
    "numba",
    "numpy",
    "ot",
    "pandas",
    "scanpy",
    "scipy",
    "scipy.sparse",
    "scipy.spatial",
    "scipy.stats",
    "seaborn",
    "skimage",
    "skimage.metrics",
    "sklearn",
    "sklearn.metrics",
    "sklearn.metrics.cluster",
    "sklearn.utils",
    "sklearn.utils.sparsefuncs",
    "sparse_dot_mkl",
    "squidpy",
    "statsmodels",
    "torch",
    "tqdm",
]

# Ensure heavy optional deps are safely mocked when absent.
# Autosummary imports modules early; proactively inject MagicMocks only
# for modules that fail to import, both locally and on RTD.
from unittest.mock import MagicMock

class _MockModule(MagicMock):
    @classmethod
    def __getattr__(cls, name):
        return MagicMock()

for module_name in autodoc_mock_imports:
    try:
        __import__(module_name)
    except Exception:
        if module_name not in sys.modules:
            sys.modules[module_name] = _MockModule()


autosummary_generate = True
# Avoid dumping full Methods/Attributes tables for classes
autodoc_default_options = {
    'members': True,
    'undoc-members': False,
    'show-inheritance': False,
    'member-order': 'bysource',
}

napoleon_include_special_with_doc = True
napoleon_include_private_with_doc = True

# -- Options for HTML output -------------------------------------------------

html_theme = "sphinx_rtd_theme"
html_static_path = ["source/_static"] if (DOCS_SOURCE / "source" / "_static").exists() else []
html_css_files = ["revise.css"]
html_title = "REVISE documentation"

# Navigation UX tweaks for Read the Docs theme
html_theme_options = {
    # Keep the sidebar expanded; don't collapse on navigation
    "collapse_navigation": False,
    # Preserve sidebar scroll/position between pages
    "sticky_navigation": True,
    # Control depth of the sidebar tree
    "navigation_depth": 4,
    # Keep prev/next at bottom to reduce header movement
    "prev_next_buttons_location": "bottom",
    # Show only document titles in the sidebar (hides per-page headings)
    "titles_only": False,
}


# -- API doc automation ------------------------------------------------------
# Stub generation is handled manually via `sphinx-autogen`.
 
# Set the root document to a top-level index, so that Sphinx
# generates an HTML `index.html` at the output root (required by RTD).
root_doc = "index"

# Never execute notebooks during doc builds; use stored outputs only.
nbsphinx_execute = "never"
