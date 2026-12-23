Installation
------------

epiScanpy needs **Python 3.12 or 3.13**. The easiest way to get a clean setup is
`uv <https://docs.astral.sh/uv/>`__, a fast installer that can also download the right
Python version for you. You do not need conda.

.. note::

   The version on PyPI (``pip install episcanpy``) is older (0.4.0) and does not contain
   the features described in these docs. Install from GitHub as shown below.

Install with uv (recommended)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

1. Install uv once (see the `uv installation page <https://docs.astral.sh/uv/getting-started/installation/>`__)::

       pip install uv

2. Create an isolated environment in your project folder and activate it::

       uv venv --python 3.12 .venv
       source .venv/bin/activate        # Windows: .venv\Scripts\activate

3. Install epiScanpy::

       uv pip install "episcanpy @ git+https://github.com/adRn-s/epiScanpy@upcoming"

All dependencies are installed automatically, including ``scanpy``, ``anndata``,
``mudata`` and ``snapatac2``.

Install with pip
~~~~~~~~~~~~~~~~

The same works with the standard tools::

    python3.12 -m venv .venv
    source .venv/bin/activate        # Windows: .venv\Scripts\activate
    pip install "episcanpy @ git+https://github.com/adRn-s/epiScanpy@upcoming"

If you already use conda
~~~~~~~~~~~~~~~~~~~~~~~~

Create an environment with a supported Python, then install with pip inside it::

    conda create -n episcanpy python=3.12
    conda activate episcanpy
    pip install "episcanpy @ git+https://github.com/adRn-s/epiScanpy@upcoming"

(The old ``conda install -c annadanese episcanpy`` package is outdated; do not use it.)

Check that it works
~~~~~~~~~~~~~~~~~~~

::

    python -c "import episcanpy as epi; print(epi.__version__)"

Use it in Jupyter
~~~~~~~~~~~~~~~~~

To run the :doc:`tutorials <examples>` in Jupyter, install Jupyter into the same environment and
register it as a kernel::

    uv pip install jupyterlab ipykernel
    python -m ipykernel install --user --name episcanpy
    jupyter lab

Then choose the ``episcanpy`` kernel in the notebook.

Platforms
~~~~~~~~~

Linux and macOS are the supported platforms; the install was tested on Linux. On Windows,
``pysam`` is not installed, so the functions that read BAM or fragment files directly
(for example ``epi.ct.bld_mtx_fly``) are not available.

Working on the documentation
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Install the optional documentation tools and build the pages. The tutorials need the
``pandoc`` program as well (for example ``conda install pandoc``, ``brew install pandoc`` or
``sudo apt install pandoc``)::

    uv pip install -e ".[doc]"
    cd docs
    sphinx-build -b html . _build/html

Older Python or numpy
~~~~~~~~~~~~~~~~~~~~~

If you must stay on Python 3.10/3.11, numpy 1 or anndata 0.10, use the previous line of
epiScanpy. It does not have the new features described in these docs. Pin the old versions
yourself, otherwise pip installs the newest numpy and anndata::

    pip install "episcanpy @ git+https://github.com/adRn-s/epiScanpy@legacy_compat" "numpy<2" "anndata<0.11"
