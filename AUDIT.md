# AUDIT.md — epiScanpy Upstream Backlog & Test Data (2026-09-24)

## Overview

This document captures the state of the original epiScanpy repository (`colomemaria/epiScanpy` upstream) as of September 2026, including open issues, PRs, stale branches, and publicly available test data. Use this for:
- Prioritizing bug fixes and feature requests
- Understanding pre-existing debt and maintenance needs
- Sourcing benchmark/regression test data
- Triaging contributions from upstream

---

## GitHub Audit: colomemaria/epiScanpy (Upstream)

**Repository:** https://github.com/colomemaria/epiScanpy  
**License:** BSD-3-Clause  
**Stats:** 153 stars, 35 forks, 29 open issues, 3 open PRs, 13 branches (11 stale >3mo)

### Issue Triage

#### 🔴 **Critical/Recent** (last 12 months, likely blocking users)

| ID  | Title | Date | Comments | Priority | Action |
|-----|-------|------|----------|----------|--------|
| #142 | unable to import due to numpy versioning? | Jul 30, 2025 | 2 | HIGH | Investigate numpy 2.x compatibility; may relate to Phase 1a (anndata) |
| #140 | Unable to import episcanpy after successful pip install | Nov 24, 2024 | 1 | HIGH | Same as #142; confirm if numpy or anndata-related |
| #139 | Issue with `epi.pp.pca`: Unexpected Argument Error | Jun 13, 2024 | 0 | MEDIUM | Likely deprecation in scipy/sklearn; needs reproduction |
| #138 | epi.ct.bld_mtx_bed drops information from certain threads | Dec 15, 2023 | 0 | HIGH | Soft-deprecated in current work; fix or close with note |
| #137 | Installation on Mac M2 | Sep 19, 2023 | 1 | LOW | M1/M2 arm64 arch issue; may resolve with pyproject.toml + universal wheels |

#### 🟡 **Stale Issues** (2+ years, no response)

**Algorithm/Core Bugs (fixable, high value):**
- #134 (Mar 20, 2023): Bug in silhouette score calculation — likely sklearn API change
- #122 (Jun 2022): Error in Generating Methylation Count Matrices — core functionality, needs attention
- #100 (Jun 2021): Problems with episcanpy.ct.bld_mtx_fly() — soft-deprecated; close with link to SnapATAC2

**User Questions (can close as wontfix or doc):**
- #132 (Dec 2022): TF-gene or peak-gene relation method — feature request; consider future roadmap
- #130 (Nov 2022): Import Error when Importing on Python 3.9 — likely resolved by Phase 1a
- #125 (Sep 2022): installation requires python 3.7+ (doc error) — documentation only
- #124 (Sep 2022): Running time questions for epi.tl.geneactivity — soft-deprecated
- #120 (May 2022): Future plans — strategic inquiry; now documented in AGENTS.md
- #117 (Feb 2022): QC parameters for scATAC-seq — user guidance, low priority

**Oldest Issues (4+ years, minimal discussion):**
- #31 (Jul 2019): multimodality — foundational; likely related to MultiData design (now in scope)
- #48 (Nov 2019): Suggestion: add unit testing — feature request, no discussion; *addressed in AGENTS.md Phase 2c*
- #50 (Jan 2020): Incompatibility with scanpy 1.4.5post3 — likely resolved
- #68 (Sep 2020): Help needed preprocessing scATAC — user question
- #73 (Nov 2020): rank_feat_groups_matrixplot explanation — user question
- #83 (Feb 2021): About snap2anndata — user question

**Bulk categorization:**
- **Import/Compatibility errors:** 5 issues (#142, #140, #139, #130, #137) → **Phase 1a/1b dependency fixes**
- **Matrix building bugs:** 3 issues (#138, #122, #100) → **Soft-deprecated (#100) or Phase 2c (tests)**
- **Feature requests:** 3 issues (#132, #120, #48) → **Roadmap-aware; can defer or close gracefully**
- **Documentation/user questions:** 8+ issues → **Can close as wontfix with doc link or defer**

#### Recommended Issue Actions

| Action | Count | Issues | Next Step |
|--------|-------|--------|-----------|
| **Investigate** | 5 | #142, #140, #139, #138, #134 | Reproduce locally; assign to Phase 1a/1b if numpy/anndata; create PR |
| **Close (wontfix, doc)** | 10+ | #125, #124, #117, #68, #73, #83, etc. | Post comment with reason + link to AGENTS.md roadmap |
| **Close (soft-deprecation note)** | 3 | #100, #124 (geneactivity), #138 | Reference deprecation warning + SnapATAC2 link; can reopen if regression found |
| **Defer to roadmap** | 3 | #31, #48, #120, #132 | Move to GitHub Projects "Future work" board; reference AGENTS.md phases |

---

### Pull Requests

#### Open PRs (all unreviewed)

| ID  | Title | Author | Date | Age | Status | Assessment |
|-----|-------|--------|------|-----|--------|------------|
| #141 | Recursively include *.txt files in MANIFEST.in | @AbiriAmir | Mar 4, 2025 | ~6 mo | NEW | **MERGEABLE**: Fixes packaging issue (MANIFEST.in); run CI and merge if pass |
| #136 | change python-igraph to igraph | @szhorvat | Jul 21, 2023 | ~20 mo | STALE | **NEEDS REVIEW**: PyPI package renamed; verify episcanpy/logging.py:130 uses correct import; test against igraph 0.10+ |
| #135 | Update _bld_atac_mtx.py | @idriskb | May 31, 2023 | ~20 mo | STALE | **MERGEABLE**: Adds `comment` argument to read_csv for Cell Ranger TSV '#'-prefix handling; test against real BAM+annotation |

#### Recommended PR Actions

- **#141:** Merge after CI pass (quick win, unblocks packaging)
- **#136:** Review + test; likely safe; resolves igraph/python-igraph confusion
- **#135:** Merge after validation; fixes real Cell Ranger compatibility issue

---

### Stale Branches

11 of 13 branches unmerged; 8 are >1 year old. Risk: lost work or abandoned experiments.

#### Status by Branch

| Branch | Last Commit | Days Stale | Author | Purpose | Recommendation |
|--------|-------------|------------|--------|---------|-----------------|
| `master` | Dec 5, 2024 | ~280 days | HAL9032 | Main development | **ACTIVE**: Keep |
| `gh-pages` | 2024 (unclear) | <3 mo | — | RTD docs site | **ACTIVE**: Keep (auto-generated) |
| `website` | Sep 3, 2021 | 1,245 days | Anna Danese | Website update | **ARCHIVE**: No associated PR; likely superseded by `gh-pages` |
| `readthedocs` | Aug 7, 2020 | 1,997 days | Anna Danese | RTD config | **ARCHIVE**: Config likely in `master` now |
| `update_load_features` | Jul 9, 2021 | 1,310 days | Anna Danese | Correlation components | **ARCHIVE**: Check if work merged; no PR found |
| `add_fns` | Nov 15, 2022 | 806 days | Patrick Hanel | QC docstrings | **ARCHIVE**: Unclear status; check commit diff vs master |
| `count_matrices` | Oct 17, 2022 | 834 days | Patrick Hanel | Matrix refinement | **ARCHIVE**: May relate to #135 or #138; review diff vs master first |
| `gtf_fix` | Mar 13, 2023 | 689 days | Patrick Hanel | Set_filter threshold bug | **CONSIDER MERGE**: Likely bug fix; test against #134 (silhouette) |
| `find_genes_fn_fix` | Aug 30, 2021 | 1,252 days | Patrick Hanel | GTF edge case | **ARCHIVE**: Long stale; check if merged |
| `episciny_compatible` | Jul 14, 2021 | 1,268 days | Kris (kridsadakorn) | show=None coverage | **ARCHIVE**: No PR; experimental feature |
| `methylation` | Feb 14, 2021 | 1,720 days | Anna Danese | Methylation updates | **ARCHIVE or REVIEW**: Core feature (epiScanpy's own focus); check if work lost |
| `student_project` | Feb 13, 2021 | 1,721 days | Anna Danese | Student work | **ARCHIVE**: Historical; no context |

**Action:** Create GitHub issue "Branch cleanup: consolidate/archive stale branches" for triage meeting. Do NOT delete without review; some may contain valuable work (esp. `methylation`, `gtf_fix`).

---

### Maintenance Status

- **Last merge:** Dec 5, 2024 (9 months old as of Sept 2026)
- **Release cadence:** ~2 commits/year since 2021; no tagged release since v0.4.0 (Nov 2022, 4 years old)
- **Active maintainers:** HAL9032 (Patrick Hanel) — **ONLY ONE**
- **Contributor base:** ~10 external; limited review capacity
- **CI/CD:** Unknown (not listed in audit); check `.github/workflows/` locally
- **Roadmap:** None public (now documented in AGENTS.md)

**Assessment:** Project in **maintenance mode** (stable, slow churn); no milestones/projects; high issue/PR backlog reflects bandwidth constraints, not lack of interest.

---

## Test Data & Benchmarking Resources

### Public Datasets (Recommended)

All datasets are **openly accessible** via GEO or 10X. Ideal for regression testing and benchmarking.

#### 1. Buenrostro et al. 2018 — Human PBMC scATAC-seq (Recommended ⭐⭐⭐)
- **Accession:** GSE96772
- **Size:** ~3,000 human PBMCs (FAC-sorted)
- **Reference:** https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE96772
- **Paper:** https://pubmed.ncbi.nlm.nih.gov/29706549/ (Cell 173, 2018)
- **Format:** BAM files, bulk peak matrix
- **Use case:** Standard ATAC-seq preprocessing benchmark; well-studied cell types (good for validation)
- **Status:** ✅ Public, actively cited

#### 2. Cusanovich et al. 2018 — Mouse scATAC Atlas (Recommended ⭐⭐⭐)
- **Accession:** GSE111586
- **Size:** Mouse tissues (bone marrow, brain, etc.); 2+ replicates
- **Reference:** https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE111586
- **Paper:** Cell 174:1309–1324 (2018)
- **Format:** scATAC-seq peak matrices
- **Use case:** Cross-tissue, cross-replicate testing; good for batch-correction validation
- **Status:** ✅ Public, comprehensive

#### 3. Luo et al. 2017 — Mouse scBS-seq (Methylation) (Recommended ⭐⭐⭐)
- **Title:** Single-cell methylomes identify neuronal subtypes and regulatory elements in mammalian cortex
- **Accession:** GEO (specific ID not extracted; see Science supplementary)
- **Size:** Mouse frontal cortex, whole-genome bisulfite seq
- **Reference:** Science 357:600–604 (2017)
- **Format:** Methylation counts (CG, CHH contexts)
- **Use case:** **Core test case for epiScanpy methylation suite**; validates imputation, context extraction
- **Status:** ✅ Public, directly relevant to epiScanpy focus

#### 4. 10X Genomics PBMC ATAC-seq (5K cells, NextGEM)
- **URL:** https://support.10xgenomics.com/single-cell-atac/datasets/1.2.0/atac_pbmc_5k_nextgem
- **Fragments:** https://cf.10xgenomics.com/samples/cell-atac/1.2.0/atac_pbmc_5k_nextgem/atac_pbmc_5k_nextgem_fragments.tsv.gz
- **Metadata:** https://cf.10xgenomics.com/samples/cell-atac/1.2.0/atac_pbmc_5k_nextgem/atac_pbmc_5k_nextgem_singlecell.csv
- **Use case:** Modern 10X format testing; barcode+fragment validation
- **Status:** ✅ Public, CDN-hosted (fast download)

#### 5. Hackathon Tutorial Data (Pre-processed AnnData)
- **Accession:** GSE96769 (derived from Buenrostro)
- **Format:** `.h5ad` (AnnData), pre-filtered, ~50K features
- **Use case:** Quick integration tests (no BAM→MTX build step)
- **Status:** ✅ Public (but requires GEO download)

### Test Data Strategy

**Recommended workflow for CI/regression tests:**

1. **Unit tests (fast):** Use `GSE96769_anndata_top50000features_filtered.h5ad` (small, pre-processed)
2. **Integration tests (slow):** Build count matrices from `GSE96772` BAM + GTF (validate bld_mtx_fly, peak_mtx)
3. **Methylation tests:** Use Luo et al. bisulfite data (validate imputation, CG/CH extraction)
4. **Batch-effect tests:** Cusanovich multi-replicate data (validate batch correction)

**CI Storage note:** Host test data on S3 or GEO mirror to avoid repeated downloads; cache in CI runner.

---

## Publications & Citations

### Primary epiScanpy Publication

- **Title:** EpiScanpy: Epigenomics Single Cell Analysis in Python
- **Authors:** Danese A, Richter ML, Chaichoompu K, Fischer DS, Theis FJ, Colomé-Tatché M
- **Journal:** Nature Communications
- **Volume/Issue:** 12, 5675
- **Date:** September 1, 2021
- **DOI:** https://doi.org/10.1038/s41467-021-25131-3
- **URL:** https://www.nature.com/articles/s41467-021-25131-3
- **PMID:** 34471111
- **PMCID:** PMC8410937 (free full text available)

### Key Dependent Publications

Papers that epiScanpy builds upon (in docs/references.rst):

1. **Wolf et al. (2018)** — Scanpy (scRNA-seq toolkit)
   - "SCANPY: large-scale single-cell gene expression data analysis"
   - Genome Biology 19, 15 → https://doi.org/10.1186/s13059-017-1382-0

2. **Buenrostro et al. (2018)** — scATAC-seq methods
   - "Integrated Single-Cell Analysis Maps the Continuous Regulatory Landscape of Human Hematopoietic Differentiation"
   - Cell 173 → https://pubmed.ncbi.nlm.nih.gov/29706549/

3. **Cusanovich et al. (2018)** — scATAC benchmarking
   - "A Single-Cell Atlas of In Vivo Mammalian Chromatin Accessibility"
   - Cell 174:1309–1324 → GEO: GSE111586

4. **Luo et al. (2017)** — scBS-seq methylation
   - "Single-cell methylomes identify neuronal subtypes and regulatory elements in mammalian cortex"
   - Science 357:600–604

5. **Angerer et al. (2016)** — diffusion maps
   - "destiny – diffusion maps for large-scale single-cell data in R"
   - Bioinformatics → https://doi.org/10.1093/bioinformatics/btv715

### Secondary Citations (users cite epiScanpy)

No secondary citations found in this audit (would require Google Scholar API or full-text search). Suggest:
- Monitor Google Scholar alerts for "epiScanpy"
- Track citations via Crossref/Dimensions.ai
- Annual update to this AUDIT.md

---

## Recommendations for MPI-IE Team

### Immediate Actions (Phase 1, this sprint)

1. **Triage top 5 critical issues** (#142, #140, #139, #138, #134)
   - Reproduce locally; file follow-up issues if needed
   - Link to AGENTS.md phases (1a/1b for anndata/scipy fixes)

2. **Merge low-risk PRs** (#141, #135, #136)
   - Test against CI
   - Closes packaging + Cell Ranger compatibility debt

3. **Close stale issues gracefully** (next 10)
   - Post comment with rationale + link to AGENTS.md roadmap
   - Offer to reopen if user provides new data/context

### Short-term Roadmap (Phase 2-3, next 3 months)

4. **Archive stale branches** (set up board; do not delete)
   - Preserve history; document decision

5. **Set up CI/testing** (Phase 2b)
   - Use public datasets above as regression test data
   - Add GitHub Actions workflow

6. **Add documentation** (Phase 3a/3b)
   - Methylation workflows (Luo et al. as primary test)
   - Experimental design (time-course, paired-sample)

### Long-term (Phase 4+, community contribution)

7. **Revisit methylation & MultiData branches** (e.g., `methylation` stale branch)
   - Extract any valuable work; consider merge or archive
   - Document decision + rationale in commit message

## Dead-Code Removal Plan (Future Release, Not Current Sprint)

`episcanpy/count_matrix/_bld_met_mtx.py` contains 8 functions with no callers
anywhere in the codebase — dead code, confirmed by call-graph trace from the
only live entry point (`build_count_mtx`) plus a repo-wide grep (no script,
test, or CLI touches them; the package also has no `console_scripts` entry
point and no `if __name__ == "__main__"` guard): `write_not_sparse_meth`,
`extract_methylation`, `extract_feature_names`, `read_meth_file`,
`filter_and_average_features`, `filter_and_average_features_chrm`,
`prep_methlevels`, `make_list`.

Each now emits a `FutureWarning` on call (added this sprint) pointing here.
They remain fully functional in the meantime — this is a deprecation notice,
not a removal.

**Plan:**
- Removal target: next minor release **after** the one currently in progress
  (not this release — give downstream scripts that import `_bld_met_mtx`
  directly, one release cycle of warning before the dead code is deleted).
- Before removal, grep MPI-IE downstream repos (BigRedButton,
  nanoporeReads_dataTransfer, ATACofthesnake) for direct imports of these
  8 names to confirm no internal caller depends on them.
- `extract_feature_names` has a known latent ordering bug (iterates
  `sorted(feature.keys())` while `extract_methylation`'s call to
  `methylation_level` iterates `feature.keys()` insertion order — mismatched
  column labels if chromosome dict insertion order isn't already sorted).
  Not worth fixing given removal is already planned; do not backport the fix.

---

## References

- **Upstream repo:** https://github.com/colomemaria/epiScanpy
- **Fork (current working copy):** https://github.com/adRn-s/epiScanpy → scverse worktree
- **Documentation:** https://colomemaria.github.io/episcanpy_doc
- **PyPI:** https://pypi.org/project/episcanpy/
- **Scverse governance:** https://scverse.org
- **SnapATAC2 (deprecation target):** https://snapatac2.scverse.org

---

**Audit Date:** 2026-09-24  
**Auditor:** AI agent (scout/task)  
**Last Updated:** 2026-09-24  
**Next Audit:** 2027-03-24 (6 months) or after Phase 1 completion
