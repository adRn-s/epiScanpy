.. automodule:: episcanpy
.. note::

    This documentation reflects the current scope of epiScanpy after the scope realignment (commit efec02d). Active development focuses on:
    - DNA methylation preprocessing, imputation, and feature extraction (CG/CH context)
    - Multi-omics sample workflows (paired and unpaired) via `MultiData.to_mudata()`
    - Experimental design support (aspirational: time-course and batch effect handling)
    - Advanced ATAC-specific analyses that are incomparable with SnapATAC2 (footprinting, TSS enrichment, gene activity)

    Functions that overlap with scverse-core SnapATAC2 are deprecated and will emit a FutureWarning suggesting the SnapATAC2 equivalent. They remain functional but are not recommended for new projects.

API
===

Import epiScanpy's high-level API as::

   import episcanpy.api as epi

Count Matrices: CT
------------------

Loading data, loading annotations, building count matrices, filtering of lowly covered methylation variables.
Filtering of lowly covered cells.

Genomic regions and fragments
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Genomic intervals and fragment counting in plain numpy/pandas (no SnapATAC2 needed). :class:`RegionSet` follows BED conventions (0-based, half-open).

.. currentmodule:: episcanpy.api

.. autosummary::
   :toctree: .

   RegionSet
   FragmentSet
   count_features

Building count matrices
~~~~~~~~~~~~~~~~~~~~~~~

Quickly build a count matrix from tsv/tbi file.

.. currentmodule:: episcanpy.api

.. autosummary::
   :toctree: .

   ct.bld_mtx_fly

Load features
~~~~~~~~~~~~~

In order to build a count matrix for either methylation or open chromatin data, loading the segmentation of the genome of interest or the set of features of interest is a prerequirement.

.. autosummary::
   :toctree: .

   ct.load_features
   ct.make_windows
   ct.size_feature_norm
   ct.plot_size_features
   ct.name_features

Reading methylation file
~~~~~~~~~~~~~~~~~~~~~~~~

Functions to read methylation files, extract methylation and buildthe count matrices:


.. autosummary::
   :toctree: .

   ct.build_count_mtx
   ct.read_cyt_summary
   ct.load_met_noimput


Reading open chromatin(ATAC) file
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

ATAC-seq specific functions to build count matrices and load data:


.. autosummary::
   :toctree: .

   ct.bld_mtx_fly
   ct.save_sparse_mtx


General functions
~~~~~~~~~~~~~~~~~

Functions non -omic specific:

.. autosummary::
   :toctree: .

   ct.save_sparse_mtx



Preprocessing: PP
-----------------

Deprecated (see SnapATAC2)
~~~~~~~~~~~~~~~~~~~~~~~~~~

The following functions overlap scverse-core `SnapATAC2 <https://snapatac2.scverse.org>`__ and now emit a ``FutureWarning`` naming the SnapATAC2 equivalent. They remain fully functional.

.. autosummary::
   :toctree: .

   ct.bld_mtx_fly
   ct.peak_mtx
   ct.gene_activity_mtx
   ct.window_mtx
   ct.bld_mtx_bed
   pp.tss_enrichment
   pp.lsi
   tl.kmeans
   tl.geneactivity
   tl.motif_enrichment
   tl.search_motifs


Imputing missing data (methylation), filtering lowly covered cells or variables, correction for batch effect.

.. autosummary::
   :toctree: .

   ; pp.snap2anndata
   pp.coverage_cells
   pp.commonness_features
   pp.correlation_pc
   pp.coverage_features
   pp.density_features
   pp.select_var_feature
   pp.cal_var
   pp.variability_features
   pp.binarize
   pp.lazy
   pp.load_metadata
   pp.read_ATAC_10x
   pp.filter_cells
   pp.filter_features
   pp.normalize_total
   pp.pca
   pp.normalize_per_cell
   pp.regress_out
   pp.subsample
   pp.downsample_counts
   pp.neighbors
   pp.sparse
   pp.log1p
   pp.sparse



Methylation matrices
~~~~~~~~~~~~~~~~~~~~

Methylation specific count matrices.

.. autosummary::
   :toctree: .

   pp.imputation_met
   pp.load_met_noimput
   pp.readandimputematrix



Tools: TL
---------

.. autosummary::
   :toctree: .

   tl.rank_features

   tl.lazy

   tl.load_markers
   tl.identify_cluster

   tl.top_feature_genes
   tl.var_features_to_genes
   ; tl.find_genes_in_features
   tl.geneactivity

   tl.diffmap
   tl.draw_graph
   tl.tsne
   tl.umap
   tl.dpt

   tl.louvain
   tl.leiden
   tl.kmeans
   tl.hc
   tl.getNClusters
   tl.dendogram

   tl.ARI
   tl.AMI
   tl.homogeneity
   tl.silhouette

Multimodal integration
~~~~~~~~~~~~~~~~~~~~~~

Relate ATAC, methylation and RNA populations to each other (see the tutorial on paired ATAC and methylation data).

.. autosummary::
   :toctree: .

   tl.match_populations
   tl.population_matrix
   tl.regulatory_elements
   tl.tf_support

Time course
~~~~~~~~~~~

Time-point metadata, pseudotime and per-feature trends (see :doc:`../guide/experimental_design`).

.. autosummary::
   :toctree: .

   tl.set_timepoints
   tl.pseudotime
   tl.pseudobulk_trend

Motifs and methylation
~~~~~~~~~~~~~~~~~~~~~~

.. autosummary::
   :toctree: .

   tl.motif_methylation



Plotting: PL
------------

The plotting module :class:`episcanpy.plotting` largely parallels the ``tl.*`` and a few of the ``pp.*`` functions.
For most tools and for some preprocessing functions, you'll find a plotting function with the same name.

.. autosummary::
   :toctree: .


   pl.pca
   pl.pca_loadings
   pl.pca_overview
   pl.pca_variance_ratio

   pl.tsne
   pl.umap
   pl.diffmap
   pl.draw_graph

   pl.rank_feat_groups
   pl.rank_feat_groups_violin
   pl.rank_feat_groups_dotplot
   pl.rank_feat_groups_stacked_violin
   pl.rank_feat_groups_matrixplot
   pl.rank_feat_groups_heatmap
   pl.rank_feat_groups_tracksplot
   pl.cal_var

   pl.violin
   pl.scatter
   pl.ranking
   pl.clustermap
   pl.stacked_violin
   pl.heatmap
   pl.dotplot
   pl.matrixplot
   pl.tracksplot
   pl.dendrogram
   pl.correlation_matrix

   pl.prct_overlap
   pl.overlap_heatmap
   pl.cluster_composition
   pl.silhouette
   pl.silhouette_tot

   pl.cal_var
   pl.variability_features



