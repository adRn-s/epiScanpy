System Requirements
-------------------

Hardware requirements
~~~~~~~~~~~~~~~~~~~~~

``epiScanpy`` requires only a standard computer with enough RAM to hold your data in memory.
The :doc:`tutorials <examples>` run in seconds on a laptop.

Operating system
~~~~~~~~~~~~~~~~

* **Linux**: supported. The automated tests run on Ubuntu (see ``.github/workflows/test.yml``).
* **macOS**: expected to work, but not part of the automated tests.
* **Windows**: limited. ``pysam`` is not installed there, so functions that read BAM or fragment
  files directly (for example ``epi.ct.bld_mtx_fly``) are not available.

Python
~~~~~~

``epiScanpy`` needs **Python 3.12 or newer**. The automated tests cover Python 3.12 and 3.13,
with ``anndata`` 0.11.4 (the minimum) and the latest release.

To stay on Python 3.10/3.11, numpy 1 or ``anndata`` 0.10, use the ``legacy_compat`` release
(see :doc:`installation`). It does not include the new features.

Python dependencies
~~~~~~~~~~~~~~~~~~~

All dependencies are installed automatically. The main ones, with minimum versions, are::

  anndata >= 0.11.4
  numpy >= 2
  scanpy
  pandas
  scipy
  scikit-learn
  matplotlib
  seaborn
  statsmodels
  networkx
  numba
  umap-learn
  h5py
  biopython
  pyjaspar
  bamnostic
  pysam            (not on Windows)
  mudata >= 0.3.10
  snapatac2 >= 2.9.0

The complete list is in ``requirements.txt``.
