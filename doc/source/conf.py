"""Sphinx configuration for the orGUI documentation."""

import os
import sys

sys.path.insert(0, os.path.abspath("../.."))

import orgui

# -- Project information -----------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#project-information

project = "orGUI"
copyright = "2026, Timo Fuchs"
author = "Timo Fuchs"
release = orgui.__version__

# -- General configuration ---------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#general-configuration

extensions = [
    "sphinx.ext.autodoc",
    "sphinx.ext.autosummary",
    "sphinx.ext.coverage",
    "sphinx.ext.mathjax",
    "sphinx.ext.viewcode",
    "sphinx.ext.doctest",
    "nbsphinx",
]

autodoc_default_options = {
    "members": True,
    "member-order": "bysource",
    "show-inheritance": True,
}
autosummary_generate = True
# Publish saved figures and tables. Run Python callbacks only in Jupyter.
nbsphinx_execute = "never"
nbsphinx_requirejs_path = ""
nbsphinx_widgets_path = ""
nbsphinx_prolog = """
.. container:: notebook-download

   :download:`Download notebook </{{ env.docname }}.ipynb>`
   to run in Jupyter. This page shows saved outputs.
"""

templates_path = ["_templates"]
exclude_patterns = [
    "**/.ipynb_checkpoints",
    "**/.virtual_documents",
    # Draft with widget-only plots and a pixel displacement labelled in µm.
    "parallax/sensor_thickness_corrections.ipynb",
]

# -- Options for HTML output -------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#options-for-html-output

html_theme = "pydata_sphinx_theme"
html_title = "orGUI"
html_theme_options = {
    "navbar_align": "left",
    "navbar_persistent": ["search-button"],
    "github_url": "https://github.com/tifuchs/orGUI",
    "icon_links": [
        {
            "name": "PyPI",
            "url": "https://pypi.org/project/orGUI/",
            # PyPI logo from silx.readthedocs.io/en/v3.1.3/_static/navbar_icons/pypi.svg
            "icon": "_static/pypi.svg",
            "type": "local",
        },
    ],
    "navigation_depth": 5,
    "footer_start": ["orgui-version", "copyright"],
}
html_sidebars = {"index": []}
html_logo = "../../orgui/resources/icons/logo_v1.svg"
html_static_path = ["_static", "../../orgui/resources/icons"]
html_css_files = ["custom.css"]
