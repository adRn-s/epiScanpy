# Bug Fix Report — epiScanpy Hard-Fork

For a reader with no bioinformatics background: this codebase processes **DNA
methylation** data from single cells. A sequencer reports, for positions
called **cytosines** (one of the four DNA letters, C), how many sequencing
reads at that position showed it as "methylated" vs. "unmethylated" — two raw
integer counts per position. The code groups nearby cytosines into genomic
**bins** (fixed-size windows along a chromosome) and reduces that pile of
per-cytosine counts into one **methylation ratio** per bin per cell — the
numbers that later feed PCA/clustering. All of the data is held in an
`AnnData` object (`adata`), the standard container in this ecosystem: a 2D
matrix `adata.X` (cells × features) plus two side-tables `adata.obs` (per-cell
metadata) and `adata.var` (per-feature metadata).

7 bugs were found and fixed this session, all while adding test coverage
(none were reported by a user — found by writing tests against real code
paths and checking the numbers come out right). Ordered by severity: silent
data corruption first (worst — wrong answer, no error, ships to a biologist
who trusts it), then silent no-ops, then loud crashes (least severe — you
find out immediately).

---

## 1. CRITICAL — Wrong cytosine counted for every bin with 2+ cytosines

**File:** `episcanpy/count_matrix/_bld_met_mtx.py`
**Commit:** `959f2ca`
**Symptom:** none. No error, no warning. Every methylation ratio for any bin
containing more than one cytosine was silently wrong.

This is the core counting loop: for each bin, walk through the cytosines that
fall inside it and sum up their methylated/total read counts.

```python
# BEFORE
k = i+1
while k < len(cytosines) and cytosines[k][0] <= feature[c][j][1]:
    meth_reads += cytosines[i][-2]   # <-- always re-reads the FIRST cytosine (i)
    tot_reads  += cytosines[i][-1]   # <-- same bug
    nb_cyt += 1
    k += 1
```

`k` walks forward to find each additional cytosine in the bin, but the counts
added to the running total were indexed by `i` — the position of the *first*
cytosine in the bin, not the current one (`k`). For a bin with 3 cytosines,
the first cytosine's counts got added 3 times; the 2nd and 3rd cytosines'
real counts were never read at all.

```python
# AFTER
k = i+1
while k < len(cytosines) and cytosines[k][0] <= feature[c][j][1]:
    meth_reads += cytosines[k][-2]
    tot_reads  += cytosines[k][-1]
    nb_cyt += 1
    k += 1
```

**Why this is #1:** it corrupts the actual scientific result (the methylation
ratio), it's silent, and it affects the single most common case — real
genomic bins almost always contain more than one cytosine. Every downstream
analysis built on this matrix inherited wrong numbers with no indication
anything was off.

**Test added:** `test_methylation_bin_with_multiple_cytosines` in
`tests/test_smoke.py` — builds a bin with 2 cytosines with known, different
counts and checks the combined ratio matches hand-computed arithmetic.

---

## 2. CRITICAL — `readandimputematrix` silently drops a cell and shifts every feature by one column

**File:** `episcanpy/preprocessing/_readimpute.py`
**Commit:** `7419ac6`
**Symptom:** none. Function ran fine, returned a plausible-looking matrix
with the wrong shape and wrong cell/feature pairing.

The matrix file this function reads has one line per cell:
`cell_name<TAB>value1<TAB>value2<TAB>...<TAB>valueN`. There is no header row
— nothing in the codebase ever writes one for this file format. The old code
assumed there was one anyway:

```python
# BEFORE
head_var = file[0]              # <-- this is actually the FIRST CELL's data row
head_var = head_var.split('\t')
sample_names = []
data_raw = []
for l in file[1:]:              # <-- skips the first real cell entirely
    l = l.split('\t')
    sample_names.append(l[0])
    data_raw.append(l[1:])
...
for index in range(1, len(head_var[1:])):   # off-by-one on top of the above
    ...
    name_windows_covered.append(head_var[index])  # feature "names" are actually cell 1's values
```

Net effect: cell 1 is thrown away pretending to be a header, every feature's
"name" is actually a stray data value from that discarded cell, and the
feature index used to pull column data off by one.

```python
# AFTER
sample_names = []
data_raw = []
for l in file:                         # every line is real data
    l = l.rstrip('\n').split('\t')
    sample_names.append(l[0])
    data_raw.append(l[1:])

n_features = len(data_raw[0])
...
for index in range(n_features):        # correct range, no skip
    ...
    name_windows_covered.append(str(index))
```

Also fixed in the same commit: the final matrix was built with `np.matrix(...)`
(a deprecated numpy type) holding **strings**, not numbers — any downstream
`np.isnan()` call on it would crash with a `TypeError` rather than finding
missing values:

```python
# BEFORE
imputed_matrix = np.matrix(imputed_matrix).transpose()

# AFTER
imputed_matrix = np.array(imputed_matrix, dtype=float).transpose()
```

**Why this ranks #2:** same category as bug #1 — wrong result, zero error,
and it's the kind of off-by-one that's invisible unless you know in advance
exactly how many cells and features should come out.

**Test added:** `test_readandimputematrix_roundtrip` — builds a real matrix
file via the actual writer, reads it back, asserts every cell is present and
the dtype is float with zero NaNs left over.

---

## 3. HIGH — `imputation_met(copy=False)` — the default — silently does nothing

**File:** `episcanpy/preprocessing/_readimpute.py`
**Commit:** `7419ac6`
**Symptom:** none. Function returns normally. The caller's data is completely
unchanged — missing values (`NaN`) are still there.

`imputation_met` fills in missing methylation values with the per-feature
mean. `copy=False` is the **default** argument, meaning "modify my object in
place" is what most callers get without asking for anything special.

```python
# BEFORE
adata2 = adata[:, adata.var['coverage_feature']>=number_cell_covered].copy()
for index in range(len(adata2.var_names.tolist())):
    adata2.X[:,index] = np.nan_to_num(adata2.X[:,index], nan=...)
...
if copy==False:
    adata = adata2.copy()      # <-- reassigns the LOCAL variable `adata`
else:
    return(adata2)              # copy=False falls through here with no return
```

`adata` is a local function parameter. Reassigning it with `adata = adata2.copy()`
only changes what that local name points to inside the function; it has zero
effect on the object the caller passed in. When the function returns, the
caller's `adata` still has every `NaN` it started with, and the function
returned `None`, so nothing even looks wrong unless you explicitly check for
remaining `NaN`s afterward.

```python
# AFTER
mask = (adata.var['coverage_feature'] >= number_cell_covered).to_numpy()
adata2 = adata[:, mask].copy()
for index in range(len(adata2.var_names.tolist())):
    adata2.X[:,index] = np.nan_to_num(adata2.X[:,index], nan=...)
...
if copy==False:
    adata._inplace_subset_var(mask)     # actually mutate the caller's object
    adata.X[:] = adata2.X
    adata.var['mean_feature_methylation'] = adata2.var['mean_feature_methylation']
else:
    return(adata2)
```

`_inplace_subset_var` is AnnData's own API for shrinking the object's columns
without creating a new object — the correct way to mutate "in place" in this
ecosystem.

**Why #3 and not higher:** it's a no-op, not a wrong-number bug — the data
isn't corrupted, it's just unchanged. Still dangerous because it's the
*default* call shape (nobody has to opt into `copy=False` to hit it), and a
downstream step (PCA, clustering) that can't handle `NaN` will eventually
produce a confusing crash two functions away from the real cause.

**Test added:** `test_imputation_met_inplace_default` — calls with
`copy=False`, asserts the original object actually lost its `NaN`s and the
function returned `None`; calls with `copy=True`, asserts a new object comes
back and the original is untouched.

---

## 4. HIGH — Multi-omics metadata swap: `paired` and `omic_label` overwrite each other on load

**File:** `episcanpy/_multidata.py`
**Commit:** `2dbc652`
**Symptom:** none visible immediately. Re-loading a saved `MultiData` object
(the container holding e.g. ATAC-seq data paired with methylation data for
the same cells) silently lost which samples were experimentally paired
together, and overwrote it with the wrong data.

When `MultiData.write()` saves to disk, it writes one small file recording
which omics are "paired" (`*_paired.csv`) and another recording the omic
names (`omic_label.csv`). On load, the code checks the filename to decide
which attribute to populate:

```python
# BEFORE
if "_paired.csv" in file_name:
    multi.paired = pd.read_csv(file_name, header=None).iloc[0,:].tolist()
elif "omic_label.csv" in file_name:
    multi.paired = pd.read_csv(file_name, header=None).iloc[0,:].tolist()   # <-- wrong attribute
```

Both branches wrote to `multi.paired`. Whichever file was read second (file
iteration order isn't guaranteed) won — `multi.omic_label` was left at
whatever default it started as, and `multi.paired` ended up holding the omic
*names* instead of the pairing flags, or vice versa, depending on read order.

```python
# AFTER
if "_paired.csv" in file_name:
    multi.paired = pd.read_csv(file_name, header=None).iloc[0,:].tolist()
elif "omic_label.csv" in file_name:
    multi.omic_label = pd.read_csv(file_name, header=None).iloc[0,:].tolist()
```

**Why #4:** real metadata corruption on a round-trip (save then load), not
just a crash — a scientist re-loading their own saved experiment would get
wrong pairing information with no error. Ranked below #1–#3 because it only
affects the specific `MultiData` save/load path, not every call to a core
counting function.

**Test added:** `test_multidata_paired_atac_methylation_roundtrip` — saves a
`MultiData` with `paired=[True, False]`, reloads it, asserts both `paired`
and `omic_label` come back correct and in the right attribute.

---

## 5. MEDIUM — Methylation loader returns text, not numbers

**Files:** `episcanpy/count_matrix/_load_met_ct_mtx.py`,
`episcanpy/preprocessing/_readimpute.py`
**Commit:** `2dbc652`
**Symptom:** a loud crash (`TypeError`), but several function calls away from
the actual bug, making it confusing to debug.

```python
# BEFORE
matrix = np.array(matrix)          # defaults to string dtype, since the
                                    # source data was read from a text file
# AFTER
matrix = np.array(matrix, dtype=float)
```

Without `dtype=float`, every number read from the file stayed a Python
string inside the numpy array (e.g. `'0.6'` instead of `0.6`). Nothing breaks
immediately — `AnnData` happily wraps a string matrix — but the very next
step, `imputation_met`, calls `np.isnan()` to find missing values, which
raises `TypeError: ufunc 'isnan' not supported for the input types` on a
string array. The error message points at the imputation function, not the
loader where the real bug lives.

**Why #5 and not higher:** it fails loudly and immediately on the very next
call — no silent wrong answers ship anywhere. Still worth fixing because the
error is misleading about where the actual problem is.

**Test:** covered implicitly by `test_methylation_build_and_load` (asserts
float values with `np.testing.assert_allclose`) and the newer integration
tests, which would fail at the `isnan` call if this regressed.

---

## 6. MEDIUM — Wrong pandas indexing style causes a crash on every call

**File:** `episcanpy/preprocessing/_readimpute.py`
**Commit:** `2dbc652`
**Symptom:** `KeyError`, every time, on any real feature set.

```python
# BEFORE
adata2.X[:,index] = np.nan_to_num(
    adata2.X[:,index],
    nan=adata2.var['mean_feature_methylation'][index]   # <-- positional-looking, but...
)
```

`adata2.var['mean_feature_methylation']` is a pandas `Series` whose **index**
is the feature names (e.g. `"chr1:100-200"`), not plain integers 0, 1, 2...
Square-bracket indexing (`series[index]`) on a `Series` looks up by that
label index, not by position — so `series[0]` fails unless a feature happens
to be named `"0"`. The fix uses `.iloc[index]`, pandas' explicit
**positional** accessor:

```python
# AFTER
adata2.X[:,index] = np.nan_to_num(
    adata2.X[:,index],
    nan=adata2.var['mean_feature_methylation'].iloc[index]
)
```

**Why #6, lowest of the "real bugs":** crashes immediately and obviously at
the exact line that's wrong — the stack trace points straight at the bug, no
detective work required. Annoying, not dangerous.

**Test:** covered by every integration test that calls `imputation_met` on a
multi-feature matrix (e.g. `test_methylation_workflow_load_impute_cluster`);
any regression here fails loudly and immediately.

---

## 7. LOW-MEDIUM — Library API drift: `ad.read` removed from AnnData

**File:** `episcanpy/_multidata.py`
**Commit:** `43ec98c`
**Symptom:** `AttributeError: module 'anndata' has no attribute 'read'` —
crashes immediately on import-adjacent use, on any modern `anndata` version.

```python
# BEFORE
dict_of_anndata[...] = ad.read(adata_key)

# AFTER
from . import read_h5ad
dict_of_anndata[...] = read_h5ad(adata_key)
```

`anndata.read` was a generic dispatcher that existed in old `anndata`
releases and was removed upstream; modern `anndata` expects the caller to
name the exact format (`read_h5ad`, `read_csv`, etc.). This is pure
library-version drift, not a logic bug in this codebase — it's listed last
because it's the most "obvious" failure of the bunch: it stops the whole
pipeline cold with a clear, correctly-pointing error message the moment
anyone upgrades `anndata`. Nothing subtle to find; just needed updating to
match the current API.

**Test added:** `test_read_h5ad_roundtrip` in `tests/test_smoke.py`, and
`test_multidata_roundtrip` exercises `read_multidata` end to end.

---

## Severity rationale, summarized

| Rank | Bug | Error visible? | Blast radius |
|---|---|---|---|
| 1 | Wrong cytosine counted (multi-cytosine bins) | None | Every bin with 2+ cytosines — i.e. almost all real data |
| 2 | `readandimputematrix` header/index misalignment | None | Every call to this loader |
| 3 | `imputation_met(copy=False)` no-op | None | Default call shape of a core preprocessing step |
| 4 | `MultiData` paired/omic_label swap | None | Every save→load round-trip of paired multi-omics data |
| 5 | Loader returns strings not floats | Loud, but misattributed | Every call, fails one function downstream of the bug |
| 6 | `.iloc` vs `[]` indexing | Loud, correctly attributed | Every call with named features |
| 7 | `ad.read` removed upstream | Loud, correctly attributed | Any modern `anndata` install |

Silent wrong-answer bugs (1, 2) rank above silent no-ops (3, 4), which rank
above loud crashes (5, 6, 7) — a crash tells you immediately that something
is wrong; a wrong number that looks plausible can ship into a published
analysis.

---

## Status: Phase 1 ("Guard the Fix") — done

- **1a (CI matrix):** done — `.github/workflows/test.yml`, Python 3.10–3.13 ×
  anndata{0.10.9, latest} × numpy{1, 2}, all 14 jobs green on GitHub Actions.
- **1b (smoke suite):** done — read/write round-trips, methylation build,
  MultiData round-trip.
- **1c (`pyproject.toml` migration):** deferred to Phase 0 (release prep) —
  optional, zero test/CI impact, by design.

All 11 tests pass (`uv run pytest tests/ -q`). All 7 bugs above were found by
writing those tests against real code paths, not reported by a user.
