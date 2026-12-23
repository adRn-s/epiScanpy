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
store the time point of each cell in ``adata.obs`` and tell epiScanpy about
the order:

.. code-block:: python

   import episcanpy as epi
   import scanpy as sc

   # adata.obs['timepoint'] holds values like 'day0', 'day1', 'day2'
   epi.tl.set_timepoints(adata, "timepoint", order=["day0", "day1", "day2"])

   # Subsetting by time point works as for any AnnData object
   day0_data = adata[adata.obs["timepoint"] == "day0"]

``epi.tl.set_timepoints`` turns the column into an ordered categorical and
records the schema in ``adata.uns["timecourse"]``. Two further steps are
available:

* ``epi.tl.pseudotime`` orders the cells along a diffusion pseudotime. The
  root is the cell of the earliest time point that is farthest from the last
  time point. It needs a neighbor graph (``sc.pp.neighbors``) first and
  raises an error if that graph is split into disconnected parts; in that
  case increase ``n_neighbors``. The result is stored in
  ``adata.obs['dpt_pseudotime']``.
* ``epi.tl.pseudobulk_trend`` cuts the pseudotime into bins, averages the
  cells in each bin (optionally per ``group_key``, for example per donor)
  and tests for every feature whether it rises or falls along pseudotime
  (Spearman correlation, Benjamini-Hochberg adjusted p-values). Methylation
  fractions stay fractions. The result is a table with ``rho``, ``pval``,
  ``padj`` and ``delta`` (last bin minus first bin) per feature.

.. code-block:: python

   sc.pp.neighbors(adata)
   epi.tl.pseudotime(adata)
   trend = epi.tl.pseudobulk_trend(adata, group_key="donor")
   trend.sort_values("padj").head()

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
* ``epi.tl.set_timepoints``, ``epi.tl.pseudotime`` and
  ``epi.tl.pseudobulk_trend`` for time-course data
* Basic filtering and preprocessing steps that respect experimental design

Planned Future Work
-------------------
The following features are planned but not yet implemented:

* Specialized statistical tests for paired samples
* Integrated batch correction workflows

These will be added in future releases as the package evolves.

See Also
--------
* :ref:`multidata` - Detailed MultiData API
* :ref:`preprocessing` - Methylation preprocessing functions
* :ref:`clustering` - Clustering methods that can use experimental design
