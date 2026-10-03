"""Integration tests for methylation preprocessing → imputation → clustering.

Phase 2a: Verify the differentiating methylation pipeline with realistic planted
signal rather than real GEO downloads (Luo et al. 2017 per-chromosome files total
79 GB, impractical for a checked-in fixture).
"""
import numpy as np
import pytest

import episcanpy as epi


def _write_cytosine_files(tmp_path, n_bins=50, cells_per_group=8, sparsity=0.25):
    """Generate synthetic allc-style files with planted differential methylation.

    Group 0: high methylation in bins 0-24, low in 25-49
    Group 1: inverse pattern
    Returns (file_list, true_labels).
    """
    rng = np.random.default_rng(42)
    files, labels = [], []
    
    for grp in (0, 1):
        for cell_idx in range(cells_per_group):
            name = f"g{grp}_c{cell_idx}.txt"
            rows = []
            for bin_idx in range(n_bins):
                if rng.random() < sparsity:
                    continue
                # Planted signal: bins 0-24 high meth for grp0, low for grp1
                high_zone = (bin_idx < n_bins // 2)
                p_meth = 0.85 if (high_zone == (grp == 0)) else 0.15
                
                # Write 2 cytosines per bin with binomial draws
                for offset in (5, 15):
                    pos = bin_idx * 100 + offset
                    cov = 6
                    mc = rng.binomial(cov, p_meth)
                    # Format: chr pos strand context mc_count total methylated
                    rows.append(f"1\t{pos}\t+\tCGG\t{mc}\t{cov}\t1\n")
            
            (tmp_path / name).write_text("".join(rows))
            files.append(name)
            labels.append(grp)
    
    return files, labels


def test_methylation_workflow_load_impute_cluster(tmp_path):
    """Load cytosine counts → build matrix → impute → PCA → cluster → check ARI."""
    files, truth = _write_cytosine_files(tmp_path, n_bins=50, cells_per_group=8)
    
    # Build count matrix with 50 100bp bins
    features = {"1": [[i*100, (i+1)*100] for i in range(50)]}
    out = tmp_path / "meth.tsv"
    epi.ct.build_count_mtx(
        files, features,
        path=str(tmp_path) + "/",
        output_file=str(out),
        writing_option="w",
        meth_context="CG",
        verbosity=False,
    )
    
    # Load and verify raw matrix properties
    adata = epi.ct.load_met_noimput("meth.tsv", path=str(tmp_path) + "/")
    assert adata.shape == (16, 50)
    assert adata.X.dtype in (float, np.float64, np.float32)
    assert adata.uns["omic"] == "methylation"
    
    # Imputation should fill NaNs with feature means
    nan_before = np.isnan(adata.X).sum()
    assert nan_before > 0, "Planted sparsity should produce NaNs"
    
    imputed = epi.pp.imputation_met(adata, number_cell_covered=3, copy=True)
    assert imputed is not None
    assert imputed.shape[1] <= adata.shape[1]  # May drop low-coverage features
    assert np.isnan(imputed.X).sum() == 0, "Imputation should eliminate NaNs"
    
    # PCA + clustering
    epi.pp.pca(imputed, n_comps=5)
    assert "X_pca" in imputed.obsm
    
    epi.tl.kmeans(imputed, num_clusters=2)
    assert "kmeans" in imputed.obs.columns
    
    # Verify planted signal recovered (ARI > 0.5 with 2 well-separated groups)
    imputed.obs["truth"] = [str(t) for t in truth]
    ari = epi.tl.ARI(imputed, "kmeans", "truth")
    assert ari > 0.5, f"Planted signal not recovered: ARI={ari:.3f}"


def test_multidata_paired_atac_methylation_roundtrip(tmp_path):
    """MultiData with paired=True/False list survives write/read cycle."""
    import anndata as ad
    import pandas as pd
    
    atac = ad.AnnData(
        np.arange(12, dtype=float).reshape(3, 4),
        obs=pd.DataFrame(index=["c1", "c2", "c3"]),
        var=pd.DataFrame(index=["peak1", "peak2", "peak3", "peak4"]),
    )
    atac.uns["omic"] = "atac"
    
    met = ad.AnnData(
        np.arange(6, dtype=float).reshape(3, 2) + 100,
        obs=pd.DataFrame(index=["c1", "c2", "c3"]),
        var=pd.DataFrame(index=["w1", "w2"]),
    )
    met.uns["omic"] = "methylation"
    
    md = epi.MultiData(
        anndata=[atac, met],
        omic_key=["atac", "met"],
        paired=[True, False],  # atac paired, met unpaired
    )
    
    folder = tmp_path / "multidata"
    md.write(str(folder))
    
    loaded = epi.read_multidata(str(folder))
    
    # Verify structure preserved
    assert loaded.omic_label == ["atac", "met"]
    assert loaded.paired == [True, False], "Paired list not preserved"
    
    # Verify data integrity
    np.testing.assert_array_equal(loaded.omic["atac"].X, atac.X)
    np.testing.assert_array_equal(loaded.omic["met"].X, met.X)
    assert list(loaded.omic["atac"].obs_names) == list(atac.obs_names)
    assert list(loaded.omic["met"].var_names) == list(met.var_names)


def test_imputation_met_inplace_default(tmp_path):
    """imputation_met(copy=False) (the default) must mutate adata in place.

    Regression test: copy=False previously reassigned a local variable only,
    silently leaving the caller's object completely unchanged (no error).
    """
    import anndata as ad
    import pandas as pd

    X = np.array([[1.0, np.nan, 3.0], [4.0, 5.0, np.nan], [7.0, 8.0, 9.0]])

    a = ad.AnnData(X.copy(), obs=pd.DataFrame(index=["c1", "c2", "c3"]),
                   var=pd.DataFrame(index=["f1", "f2", "f3"]))
    a.uns["omic"] = "methylation"
    ret = epi.pp.imputation_met(a, number_cell_covered=1, copy=False)
    assert ret is None, "copy=False should not return a new object"
    assert not np.isnan(a.X).any(), "copy=False should impute the caller's adata in place"

    b = ad.AnnData(X.copy(), obs=pd.DataFrame(index=["c1", "c2", "c3"]),
                   var=pd.DataFrame(index=["f1", "f2", "f3"]))
    b.uns["omic"] = "methylation"
    out = epi.pp.imputation_met(b, number_cell_covered=1, copy=True)
    assert out is not None and not np.isnan(out.X).any()
    assert np.isnan(b.X).any(), "copy=True must not mutate the original"


def test_readandimputematrix_roundtrip(tmp_path):
    """readandimputematrix() must parse build_count_mtx's header-less output.

    Regression test: the function previously treated the first data line as
    a header row (real output has none), dropping one cell and misaligning
    feature indices, and returned a string-dtype matrix instead of float.
    """
    files, _ = _write_cytosine_files(tmp_path, n_bins=15, cells_per_group=3)
    features = {"1": [[i * 100, (i + 1) * 100] for i in range(15)]}
    out = tmp_path / "meth.tsv"
    epi.ct.build_count_mtx(
        files, features,
        path=str(tmp_path) + "/",
        output_file=str(out),
        writing_option="w",
        meth_context="CG",
        verbosity=False,
    )

    adata = epi.pp.readandimputematrix(str(out), min_coverage=1)

    assert adata.shape[0] == len(files), "every cell line must be read, none treated as a header"
    assert adata.X.dtype in (float, np.float64, np.float32)
    assert np.isnan(adata.X).sum() == 0, "all missing values must be mean-imputed"
    assert set(adata.obs_names) == set(files)


def test_hc_clustering_recovers_planted_signal(tmp_path):
    """Hierarchical clustering (epi.tl.hc) should separate two distinct groups."""
    files, truth = _write_cytosine_files(tmp_path, n_bins=50, cells_per_group=8)
    features = {"1": [[i * 100, (i + 1) * 100] for i in range(50)]}
    out = tmp_path / "meth.tsv"
    epi.ct.build_count_mtx(
        files, features,
        path=str(tmp_path) + "/",
        output_file=str(out),
        writing_option="w",
        meth_context="CG",
        verbosity=False,
    )
    adata = epi.ct.load_met_noimput("meth.tsv", path=str(tmp_path) + "/")
    imputed = epi.pp.imputation_met(adata, number_cell_covered=3, copy=True)
    epi.pp.pca(imputed, n_comps=5)

    epi.tl.hc(imputed, num_clusters=2)
    assert "hc" in imputed.obs.columns

    imputed.obs["truth"] = [str(t) for t in truth]
    ari = epi.tl.ARI(imputed, "hc", "truth")
    assert ari > 0.5, f"Planted signal not recovered by hc: ARI={ari:.3f}"


def test_clustering_metrics_AMI_homogeneity():
    """AMI and homogeneity must score 1.0 for identical labels, low for shuffled."""
    import anndata as ad
    import pandas as pd

    labels = ["a", "a", "a", "a", "b", "b", "b", "b"]
    shuffled = ["a", "b", "a", "b", "a", "b", "a", "b"]

    a = ad.AnnData(
        np.zeros((8, 1)),
        obs=pd.DataFrame({"truth": labels, "same": labels, "shuffled": shuffled},
                          index=[f"c{i}" for i in range(8)]),
    )

    assert epi.tl.AMI(a, "truth", "same") == pytest.approx(1.0)
    assert epi.tl.homogeneity(a, "truth", "same") == pytest.approx(1.0)

    assert epi.tl.AMI(a, "truth", "shuffled") < 0.5
    assert epi.tl.homogeneity(a, "truth", "shuffled") < 0.5
