.. _experimental_design:

Experimental Design Support in epiScanpy
========================================

This document explains how epiScanpy handles common experimental designs
in single-cell epigenomics, including paired multi-omics samples,
time-course experiments, and batch effects.

Currently Supported Designs
---------------------------

Multi-omics Samples
~~~~~~~~~~~~~~~~~~~
When you have measurements of several modalities from the same biological
sample, keep one :class:`anndata.AnnData` per modality and combine them in a
:class:`mudata.MuData`. Whether the modalities describe the *same cells*
(e.g. 10x Multiome) or *different cells from the same sample*
(e.g. scRNA-seq plus scBS-seq) decides how obs names must be handled:

* **Paired** (same cells): keep identical obs names across modalities.
* **Unpaired** (different cells): make obs names unique per modality, e.g.
  prefix them with ``"rna:"``, ``"met:"``. MuData merges identical obs
  names into one cell, so identical barcode strings in two libraries would
  silently be treated as the same cell.

The legacy :class:`episcanpy.MultiData` container (deprecated) stores one
``paired`` flag per modality and converts to MuData with that rule applied:

.. code-block:: python

   import episcanpy as epi

   multi = epi.MultiData(
       anndata=[atac_data, meth_data],
       omic_key=["atac", "met"],
       paired=[True, False],  # atac is the reference; met are different cells
   )
   mdata = multi.to_mudata()          # requires mudata
   mdata.uns["paired"]                # {"atac": True, "met": False}

Unpaired modalities are not matched cell to cell. Do not use
``muon.pp.intersect_obs`` or weighted-nearest-neighbour methods on them;
compare modalities at the cluster or cell-type level instead.

When saving and loading MultiData objects, the pairing flags are preserved.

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
