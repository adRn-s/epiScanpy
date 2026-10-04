.. _experimental_design:

Experimental Design Support in epiScanpy
========================================

This document explains how epiScanpy handles common experimental designs
in single-cell epigenomics, including paired multi-omics samples,
time-course experiments, and batch effects.

Currently Supported Designs
---------------------------

Paired Multi-omics Samples
~~~~~~~~~~~~~~~~~~~~~~~~~~
When you have multiple measurements from the same biological sample
(e.g., both ATAC-seq and methylation data from the same single cell),
epiScanpy represents this using the :class:`episcanpy.MultiData` container.

The ``paired`` attribute of a MultiData object is a boolean list indicating
whether each sample has measurements in all modalities:

.. code-block:: python

   import episcanpy as epi

   # Create MultiData with ATAC and methylation data
   multi = epi.MultiData([atac_data, meth_data])

   # For fully paired data (every sample has both measurements):
   multi.paired = [True] * len(atac_data.obs_names)

   # For partially paired data:
   multi.paired = [True, False, True, ...]  # True where both modalities exist

When saving and loading MultiData objects, the pairing information is
preserved automatically.

Time-course Experiments
~~~~~~~~~~~~~~~~~~~~~~~
For experiments where samples are collected at multiple time points,
epiScanpy uses standard AnnData conventions:

* Store time point information in ``adata.obs`` using a categorical column
  (e.g., ``adata.obs['timepoint']``)
* Use this column for subsetting, grouping, or as a covariate in downstream
  analysis

Example:

.. code-block:: python

   # Assume adata.obs contains a 'timepoint' column with values like
   # 'day0', 'day1', 'day2', etc.
   day0_data = adata[adata.obs['timepoint'] == 'day0']
   day1_data = adata[adata.obs['timepoint'] == 'day1']

   # Compare methylation between time points using standard statistical tests

Batch Effects
~~~~~~~~~~~~~
Technical batch effects (e.g., samples processed on different days or by
different technicians) can be handled similarly:

* Store batch information in ``adata.obs['batch']``
* Use batch correction tools from scanpy or scikit-learn during preprocessing
* Include batch as a covariate in differential analysis

What epiScanpy Currently Supports
---------------------------------
epiScanpy provides the data structures and basic workflows to represent
these experimental designs:

* :class:`episcanpy.MultiData` for paired multi-omics data
* Standard AnnData ``obs`` and ``var`` columns for sample and feature metadata
* Functions to read/write paired data while preserving pairing information
* Basic filtering and preprocessing steps that respect experimental design

Planned Future Work
-------------------
The following features are planned but not yet implemented:

* Longitudinal analysis functions for time-course data
* Specialized statistical tests for paired samples
* Integrated batch correction workflows
* Trajectory inference for epigenetic dynamics

These will be added in future releases as the package evolves.

See Also
--------
* :ref:`multidata` - Detailed MultiData API
* :ref:`preprocessing` - Methylation preprocessing functions
* :ref:`clustering` - Clustering methods that can use experimental design
