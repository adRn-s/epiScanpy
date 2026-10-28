.. note::

   Also see the `release notes <https://scanpy.readthedocs.io>`__ of :mod:`scanpy`.
   
   Also see the `release notes <https://anndata.readthedocs.io>`__ of :mod:`anndata`.


.. role:: small

.. role:: smaller


Unreleased
--------------------------------------

Added ``epi.RegionSet`` (4a.2): genomic intervals with BED coordinates (0-based,
half-open) and ``overlap``, ``intersect``, ``extend``, ``from_bed``,
``from_var_names``, ``from_points`` (CpG sites, with an explicit 0/1-based flag).
SnapATAC2 has no region-overlap API, so this is own code (numpy only).

Fixed ``ImportError: cannot import name 'read' from 'anndata'`` on anndata >= 0.11
(GitHub issues #142, #140, #137). ``epi.read`` remains available as an alias of
``read_h5ad``. Also replaced the removed ``scipy.stats.stats`` import path with
``scipy.stats``. epiScanpy now imports cleanly on anndata 0.13 / numpy 2 / scipy 1.18
as well as on anndata 0.10 / numpy 1.

Fixed ``epi.read_multidata`` failing with ``KeyError`` for omic keys whose last
characters are in ``h5ad`` (for example ``"rna"``, ``"scatac_d"``). It stripped
characters instead of the ``.h5ad`` suffix. It now matches each file to the key
listed in ``omic_keys.csv``.

Fixed methylation counts for features loaded from a BED file. allc positions are
1-based but BED starts are 0-based, and ``methylation_level`` also counted the
cytosine at the base just before each BED feature. ``epi.ct.load_features_bed``
now returns a ``dict`` subclass that records the BED convention and
``methylation_level`` honours it. GTF/GFF features and ``make_windows`` bins are
unchanged. Methylation matrices built from BED features before this release can
differ slightly (about 1% of bins on a synthetic cell); rebuild them to get the
corrected values.

Fixed ``load_features_gtf`` returning no features (or integer chromosome keys) for a GTF whose
chromosome names are all numeric: ``seqname`` is now always read as text.

Added ``epi.count_features(fragments, regions, mode)`` (4a.3): count fragments
per cell and per :class:`~episcanpy.RegionSet` region, in pure numpy/pandas.
``mode="overlap"`` matches ``ct.peak_mtx(mode="overlap")`` and SnapATAC2
``counting_strategy="fragment"``; ``mode="insertion"`` matches
``ct.peak_mtx(mode="transposition")``. ``obs`` is the barcode, ``var`` the
region, in the order given.

Added ``epi.FragmentSet`` (4a.2): fragment intervals as a Layer-1 object,
``FragmentSet.from_fragments(file)`` (same file format as ``count_features``)
and ``.count(regions, mode)`` → the same AnnData. The counting core is shared
with ``count_features``.

Added a ``representation`` argument to ``epi.pp.lsi`` / ``epi.tl.lsi`` (4a.3):
the input LSI decomposes can be ``"X"``/``"counts"`` (the counts matrix) or a
layer name (default ``"tf-idf"``); ``tf_idf_layer`` remains a legacy alias. The
result is still stored in ``obsm["X_lsi"]``.

Added ``FutureWarning`` deprecation notices to functions overlapping scverse-core
`SnapATAC2 <https://snapatac2.scverse.org>`__ (count-matrix building, LSI, k-means,
TSS enrichment, gene activity, motif enrichment/search). Functions remain fully
functional.

``MultiData`` now emits a ``FutureWarning``. Added ``MultiData.to_mudata()``
(requires ``mudata``): modalities with ``paired=False`` get their obs names
prefixed with ``"<omic_key>:"`` so identical barcodes from different cells
cannot merge; ``paired=True`` modalities keep their obs names. Per-modality
pairing flags are stored in ``mdata.uns["paired"]``.

Added multimodal population-level integration API (4b):

* ``epi.tl.match_populations(rna_adata, atac_adata, meth_adata=None, gene_activity=...)`` —
  RNA clusters ↔ ATAC clusters: Pearson r of cluster centroids over shared genes
  (``gene_activity`` is the AnnData from ``epi.tl.geneactivity``, same cells as
  ``atac_adata``). ATAC clusters ↔ methylation clusters: Pearson r over overlapping
  (peak, region) pairs (``RegionSet.overlap``); the most negative r (accessible =
  hypomethylated) picks the methylation cluster. Returns one row per
  (RNA, ATAC) cluster pair with correlations, overlap count and a ``matched`` flag.

* ``epi.tl.population_matrix(mdata, pop_map, ...)`` —
  Builds a per-population × multimodal feature matrix from a ``MuData`` and the
  matched rows of ``match_populations``. Cells are selected by cluster label per
  modality. Modalities must share one (gene-level) feature space; ``features``
  defaults to the shared ``var_names``. Columns are a MultiIndex ``(modality, feature)``
  with aggregated (mean/sum) values per population.

* ``epi.tl.regulatory_elements(pop_matrix, ...)`` —
  Classifies regulatory elements per population from multimodal signals:
  RNA↑ + ATAC↑ + meth↓ → ``active``; RNA↓ + ATAC↓ + meth↑ → ``repressed``;
  otherwise ``ambiguous``. Uses z-scores across populations per modality.

* ``epi.tl.tf_support(atac_adata, tf_names, rna_adata=None, meth_adata=None, ...)`` —
  Three-layer TF hypothesis check on results of ``search_motifs`` + ``motif_enrichment``
  (run first on ``atac_adata``): (1) motif enriched (BH p < alpha) in the cluster's
  DA peaks, (2) TF expressed in the cluster's RNA cells, (3) peaks with the motif
  overlap methylation regions that are hypomethylated in the cluster's cells.
  Returns per-TF-per-cluster support score (0–3).

Fixed ``epi.tl.search_motifs``: it crashed in every worker (and hung) with Biopython 1.88 / numpy 2,
because the maximum motif score was found by searching the consensus sequence; it now uses ``pssm.max``.
``epi.tl.tf_support`` matches TF names case-insensitively (JASPAR: ``Spi1``).

Added motif-methylation association (4d):

* ``epi.tl.motif_methylation(atac_adata, meth_adata, cluster_key=None, min_peaks=10)`` —
  Per motif (from ``search_motifs``; ``motif`` = JASPAR id, a TF can have several) and methylation cluster, compares mean methylation
  of peaks with a motif hit against all other peaks (Mann-Whitney U, BH-adjusted).
  Peak methylation is the mean over overlapping methylation regions
  (``RegionSet.overlap``). Negative ``delta`` = motif peaks hypomethylated. This is an
  association test on peak-level data, not single-molecule footprinting; it cannot
  tell which side (TF binding vs. methylation) is causal.

Added a time-course API (4c):

* ``epi.tl.set_timepoints(adata, time_key, order)`` — stores ``obs[time_key]`` as an
  ordered categorical and the schema in ``uns["timecourse"]``.

* ``epi.tl.pseudotime(adata, n_dcs=10)`` — diffusion pseudotime (``obs["dpt_pseudotime"]``),
  rooted at the earliest-time-point cell farthest from the last time point in
  diffusion space. Needs ``sc.pp.neighbors``; raises if the neighbor graph is
  disconnected (DPT is undefined across components).

* ``epi.tl.pseudobulk_trend(adata, pseudotime_key="dpt_pseudotime", n_bins=5, group_key=None, min_cells=3)`` —
  pseudo-bulk profiles per pseudotime bin (and per ``group_key``, e.g. donor), then a
  per-feature Spearman trend test with Benjamini-Hochberg ``padj`` and ``delta``
  (last bin minus first bin). Means keep methylation fractions as fractions, so it
  works directly on methylation matrices.

**Breaking (new line, not the ``legacy_compat`` release):** requires Python >= 3.12,
numpy >= 2 and anndata >= 0.11.4. ``mudata`` (>= 0.3.10) and ``snapatac2`` (>= 2.9.0)
are now hard dependencies. Python 3.10/3.11, numpy 1 and anndata 0.10 users should
stay on the ``legacy_compat`` release. CI now tests Python 3.12/3.13 against
anndata 0.11.4 (the floor) and the latest anndata.

Added ``FutureWarning`` deprecation notices to 8 functions in
``episcanpy.count_matrix._bld_met_mtx`` with no callers anywhere in the
codebase — dead code (``write_not_sparse_meth``, ``extract_methylation``,
``extract_feature_names``, ``read_meth_file``, ``filter_and_average_features``,
``filter_and_average_features_chrm``, ``prep_methlevels``, ``make_list``).
Removal planned for a future release; see ``AUDIT.md`` for the plan.



Version 0.2.0 :small:`August 7, 2020`
--------------------------------------

This release deal with the compatibility problems with the latest version of scanpy. 
Additionally, it contains new features to build quick custom count matrices (bld_mtx_fly),
to convert snap into h5ad files (snap2anndata) or build gene activity matrices (geneactivity).


Version 0.1.8 :small:`November 5, 2019`
--------------------------------------

Release new processing function & quality controls. 




Version 0.1.7 :small:`November 5, 2019`
--------------------------------------

Release for SCOG epiScanpy Hackathon in Saarbrucken.

This version is not fully compatible with previous version. 


Version 0.1.0 :small:`May 10, 2019`
--------------------------------------

Initial release.
