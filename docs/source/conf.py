# Configuration file for the Sphinx documentation builder.
#
# For the full list of built-in configuration values, see the documentation:
# https://www.sphinx-doc.org/en/master/usage/configuration.html

# -- Project information -----------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#project-information

project = 'baltic'
copyright = '2026, Gytis Dudas & Barney Potter'
author = 'Gytis Dudas & Barney Potter'
release = 'v1.0 (Cedar)'

# -- General configuration ---------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#general-configuration

extensions = [
    'sphinx.ext.autodoc',
    'sphinx.ext.intersphinx',
    'sphinx_llm.txt',  # writes llms.txt, llms-full.txt and per-page .md into the HTML build
]

intersphinx_mapping = {
    'python': ('https://docs.python.org/3/', None),
    'matplotlib': ('https://matplotlib.org/stable/', None),
    'biopython': ('https://biopython.org/docs/latest/', None),
    'scipy': ('https://docs.scipy.org/doc/scipy/', None),
}

templates_path = ['_templates']
exclude_patterns = []

# Render each class's ``__init__`` docstring (constructor **Parameters** and
# **Examples**) directly below the class docstring. The default ("class") drops
# ``__init__`` docstrings entirely.
autoclass_content = 'both'



# -- Options for HTML output -------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#options-for-html-output

html_theme = 'furo'
html_static_path = ['_static']
html_css_files = ['copybutton.css']
html_js_files = ['copybutton.js']

# Let ``furo`` use its built-in sidebar configuration.

# -- sphinx-llm (llms.txt) ---------------------------------------------------
# https://github.com/NVIDIA/sphinx-llm

llms_txt_description = 'baltic is a Python library for parsing, manipulating, and visualizing phylogenetic trees.'
llms_txt_full_build = True  # off by default; also emit llms-full.txt
