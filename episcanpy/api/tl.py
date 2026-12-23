from ..tools._regulatory import regulatory_elements
#from ..tools._impute_meth import readandimputematrix
from ..tools._features_selection import rank_features
from ..tools._silhouette import silhouette
from ..tools._recipe import lazy
from ..tools._cell_id import load_markers, identify_cluster
from ..tools._top_feature_genes import top_feature_genes, var_features_to_genes
#from ..tools._find_genes2 import find_genes_in_features
from ..tools._scanpy_fct import pca, diffmap, draw_graph, tsne, umap
#from ..tools._scanpy_fct import louvain, leiden
from ..tools._scanpy_fct import dendogram
from ..tools._find_genes import find_genes
from scanpy.tools import dpt

from ..tools._population import match_populations
from ..tools._clustering import getNClusters
from ..tools._clustering import kmeans, hc
from ..tools._clustering import ARI, AMI, homogeneity
from scanpy.tools import louvain, leiden
from ..tools._geneactivity import geneactivity

from ..tools._impute_gene_methylation import imputation_feature
from ..tools._comparisons import transfer_obs, imputation

from ..preprocessing._decomposition import tfidf, lsi
from ..tools._tf_support import tf_support
from ..tools._motif_methylation import motif_methylation
from ..preprocessing._decomposition import nmf, fa
from ..tools._population_matrix import population_matrix
from ..tools._regulatory import regulatory_elements
from ..tools._tf_support import tf_support
from ..tools._timecourse import set_timepoints, pseudotime, pseudobulk_trend
from ..tools._motif_search import search_motifs
from ..tools._enrichment_analysis import motif_enrichment
