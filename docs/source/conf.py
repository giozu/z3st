# SPDX-License-Identifier: Apache-2.0
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---
# Z3ST: An open-source FEniCSx framework for thermo-mechanical analysis
# Author: Giovanni Zullo
# Version: 0.4.1 (2026)
# --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. --- --.. ..- .-.. .-.. ---

# ============================================================================
# IMPORTS AND PATHS
# ============================================================================

import os
import sys

# Add project paths so autodoc finds your Python modules
sys.path.insert(0, os.path.abspath("../.."))
sys.path.insert(0, os.path.abspath("../../core"))
sys.path.insert(0, os.path.abspath("../../materials"))
sys.path.insert(0, os.path.abspath("../../models"))
sys.path.insert(0, os.path.abspath("../../utils"))

# ============================================================================
# PROJECT INFORMATION
# ============================================================================

project = "Z3ST"
copyright = "2025-2026, Giovanni Zullo, Politecnico di Milano"
author = "Giovanni Zullo"
release = "0.4.1"

# ============================================================================
# GENERAL CONFIGURATION
# ============================================================================

extensions = [
    # Core Sphinx extensions
    "sphinx.ext.autodoc",
    "sphinx.ext.autosummary",
    "sphinx.ext.napoleon",
    "sphinx.ext.mathjax",
    "sphinx.ext.viewcode",
    "sphinx.ext.todo",
    "sphinx.ext.ifconfig",
    # Type hints and doc improvements
    "sphinx_autodoc_typehints",
    "myst_nb",  # Markdown support (it loads myst_parser) and the notebooks of tutorials/fenicsx
    "sphinxcontrib.mermaid",  # renders the ```mermaid blocks in architecture.md
]

templates_path = ["_templates"]
exclude_patterns = ["_build", "Thumbs.db", ".DS_Store", "images/**/*.md", "images/**/*.rst"]

language = "en"

# ============================================================================
# AUTODOC & NAPOLEON SETTINGS
# ============================================================================

autodoc_member_order = "bysource"  # preserves order of code
autodoc_typehints = "description"  # show type hints in function docs

# Heavy compiled dependencies (FEniCSx stack, MPI, mesh/visualisation) are not
# importable in a plain docs/CI environment. Mock them so autodoc can introspect
# the z3st modules from their source without importing the real packages.
autodoc_mock_imports = [
    "dolfinx",
    "basix",
    "ufl",
    "mpi4py",
    "petsc4py",
    "pyvista",
    "h5py",
    "gmsh",
    "scipy",
    "torch",
    "shapely",
    "meshio",
    "dolfinx_external_operator",
]
autodoc_default_options = {
    "members": True,
    "undoc-members": True,
    "show-inheritance": True,
    "private-members": False,
}

autosummary_generate = True
napoleon_google_docstring = True
napoleon_numpy_docstring = True
napoleon_include_init_with_doc = True
# napoleon_include_special_with_doc = True
add_module_names = False

# ============================================================================
# HTML OUTPUT
# ============================================================================

# You can use either sphinx_book_theme (modern) or sphinx_rtd_theme (classic)
# If you prefer the modern style, uncomment the book theme lines below.

# html_theme = "sphinx_book_theme"
# html_theme_options = {
#     "repository_url": "https://github.com/giozu/z3st",
#     "use_repository_button": True,
#     "use_download_button": False,
#     "use_fullscreen_button": True,
#     "path_to_docs": "docs/",
#     "use_sidenotes": True,
# }

# ============================================================================
# HTML OUTPUT (modern theme)
# ============================================================================

html_theme = "sphinx_book_theme"

html_theme_options = {
    "repository_url": "https://github.com/giozu/z3st",
    "use_repository_button": True,
    "use_issues_button": True,
    "use_edit_page_button": False,
    "use_fullscreen_button": True,
    "use_download_button": True,
    "path_to_docs": "docs/",
    "home_page_in_toc": True,
    "show_toc_level": 2,
    "use_sidenotes": True,
    "show_navbar_depth": 2,
    # "launch_buttons": {
    #     "binderhub_url": "",
    # },
}

html_title = "z3st documentation"
html_logo = "_static/logo/z3st-logo.svg"
html_favicon = "_static/logo/z3st-favicon.svg"
# html_static_path = ["_static"]

# ============================================================================
# MATH AND TODO OPTIONS
# ============================================================================

todo_include_todos = False
math_number_all = True
math_eqref_format = "Eq.{number}"
numfig = True

# Render math client-side with MathJax (no LaTeX/dvipng toolchain needed in CI).
html_math_renderer = "mathjax"

# ============================================================================
# MARKDOWN (MyST) CONFIGURATION
# ============================================================================

# The notebooks are shown with the outputs stored in them: the documentation
# build has no dolfinx to run them.
nb_execution_mode = "off"

myst_enable_extensions = [
    "colon_fence",  # for ::: fenced blocks
    "deflist",  # for definition lists
    "html_admonition",  # for notes, warnings, etc.
    "html_image",  # for Markdown images
    "substitution",  # for variable substitution
    "replacements",
    "dollarmath",  # $...$ and $$...$$, as GitHub renders them in a README
]
myst_heading_anchors = 3  # automatic anchors up to H3

# Route ```mermaid fenced blocks to the mermaid directive instead of rendering
# them as literal code.
myst_fence_as_directive = ["mermaid"]

# ============================================================================
# MERMAID CONFIGURATION
# ============================================================================

# Diagrams are drawn client-side by mermaid.js loaded from a CDN, so the docs
# build needs no Node.js or headless browser.
mermaid_version = "10.9.1"
mermaid_output_format = "raw"
