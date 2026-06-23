"""Generate the scp-zoo cookbook notebooks (run, then execute with nbconvert).

This builds two notebooks from source so they stay in sync with the package.
Run it from the repo root; then execute the notebooks with:

    jupyter nbconvert --to notebook --execute --inplace cookbook/01_browse_and_load.ipynb
    jupyter nbconvert --to notebook --execute --inplace cookbook/02_export_and_interop.ipynb
"""

from __future__ import annotations

import nbformat as nbf
from nbformat.v4 import new_code_cell, new_markdown_cell, new_notebook

OUT = "cookbook"


def md(s):
    return new_markdown_cell(s.strip("\n"))


def code(s):
    return new_code_cell(s.strip("\n"))


# --------------------------------------------------------------------------
# 01 — browse and load
# --------------------------------------------------------------------------

nb1 = new_notebook()
nb1.cells = [
    md(
        """
# 01 · Browse and load real SCP datasets

`scp-zoo` loads published **single-cell proteomics (SCP)** datasets as
standardized scverse **AnnData** objects. This notebook:

1. lists the registry,
2. loads a real **SCoPE2 (TMT)** dataset,
3. validates it against the SCP schema,
4. prints missingness statistics (the defining feature of SCP data),
5. loads a **plexDIA** dataset for contrast.

Everything downloads on first run (cached + checksum-verified by `pooch`).
"""
    ),
    code(
        """
import scp_zoo
import numpy as np
import pandas as pd

print("scp-zoo", scp_zoo.__version__)
scp_zoo.list_datasets()
"""
    ),
    md("## The registry as a table"),
    code("scp_zoo.datasets_table()"),
    md(
        """
## Resource guard

Before any download, `scp-zoo` checks CPU / RAM / free disk and will refuse or
stream a fetch that would exceed safe limits. Here are the limits on this
machine:
"""
    ),
    code(
        """
status = scp_zoo.check_resources()
print(status.summary())
"""
    ),
    md(
        """
## Load a real dataset — SCoPE2 (Specht et al. 2021, TMT)

`load()` downloads the processed matrix, converts it to AnnData with the SCP
schema (X = log2 quantities, NaN = non-detected), and stamps provenance into
`uns['scp']`.
"""
    ),
    code(
        """
adata = scp_zoo.load("scope2_specht2021")
adata
"""
    ),
    code(
        """
# Provenance / citation / license travel with the object
prov = adata.uns["scp"]
print("dataset    :", prov["dataset"])
print("acquisition:", prov["acquisition"])
print("citation   :", prov["citation"])
print("doi        :", "https://doi.org/" + prov["doi"])
print("license    :", prov["license"])
"""
    ),
    md("## Validate against the SCP schema"),
    code(
        """
result = scp_zoo.validate_scp_anndata(adata)
print(result.report())
"""
    ),
    md(
        """
## Missingness — load the peptide-level single-cell matrix

The distributed *protein* matrices are imputed (complete). The peptide-level
single-cell matrix keeps the characteristic SCP missingness, encoded as `NaN`
(never `0`).
"""
    ),
    code(
        """
pep = scp_zoo.load("scope2_specht2021_peptides")
stats = scp_zoo.missingness_stats(pep)
print(f"shape: {pep.n_obs} cells x {pep.n_vars} peptides")
print(f"missing (NaN): {stats['missing_fraction']:.1%}")
print(f"median peptides / cell: {stats['median_proteins_per_cell']:.0f}")
print(f"median cells / peptide: {stats['median_cells_per_protein']:.0f}")
# Crucially: no hard zeros standing in for missing values
print(f"hard zeros in X: {stats['n_hard_zeros_X']}  (should be ~0 — NaN-not-zero)")
"""
    ),
    code(
        """
# Detected proteins per cell — a standard SCP QC view
detected = np.isfinite(pep.X).sum(axis=1)
print("peptides detected per cell: "
      f"min={detected.min()}, median={int(np.median(detected))}, max={detected.max()}")
pd.Series(detected, index=pep.obs_names).head()
"""
    ),
    md(
        """
## A second acquisition mode — plexDIA (Derks et al. 2022)

Same one-liner, different MS technology (multiplexed DIA, mTRAQ-3). The schema
is identical, so downstream code does not care how the data were acquired.
"""
    ),
    code(
        """
plex = scp_zoo.load("derks2022_plexdia")
print(plex)
print("acquisition:", plex.uns["scp"]["acquisition"])
print("schema valid:", scp_zoo.validate_scp_anndata(plex).ok)
"""
    ),
    md(
        """
## A third acquisition mode — pSCoPE / nPOP (Leduc et al. 2022, prioritized DDA)

`leduc2022_pscope` comes from the Bioconductor `scpdata` QFeatures object and
ships rich per-cell metadata (channel, TMT set, cell diameter, sub-cluster).
Because the only stable headless mirror is an R `.Rda`, this dataset needs an
`Rscript` on PATH; the cell below skips gracefully if R is unavailable.
"""
    ),
    code(
        """
from scp_zoo.loaders import _find_rscript

if _find_rscript() is not None:
    leduc = scp_zoo.load("leduc2022_pscope")
    print(leduc)
    print("acquisition:", leduc.uns["scp"]["acquisition"])
    print("cell types :", leduc.obs["cell_type"].value_counts().to_dict())
    print("schema valid:", scp_zoo.validate_scp_anndata(leduc).ok)
else:
    print("R not found; skipping leduc2022_pscope. "
          "See the README 'Bridge from R scpdata' for the CSV fallback.")
"""
    ),
    md(
        """
## Recap

- `scp_zoo.load(name)` → an AnnData with a harmonized schema, regardless of
  acquisition (TMT, plexDIA, ...).
- `X` is log-scale; non-detected values are `NaN`, never `0`.
- Provenance, citation, and license live in `uns['scp']`.
- `validate_scp_anndata` enforces the contract (including NaN-not-zero).

Next: **02 · Export and interop** — write `.h5ad`, open in scanpy, and hand off
to `scp-prep` / `scp-annotate`.
"""
    ),
]

nbf.write(nb1, f"{OUT}/01_browse_and_load.ipynb")


# --------------------------------------------------------------------------
# 02 — export and interop
# --------------------------------------------------------------------------

nb2 = new_notebook()
nb2.cells = [
    md(
        """
# 02 · Export and interop

This notebook takes an scp-zoo AnnData and:

1. writes it to `.h5ad`,
2. reads it back with **scanpy** and runs a standard scverse step,
3. shows the **scp-prep / scp-annotate** handoff,
4. documents the bridge to/from the R **`scpdata`** package.
"""
    ),
    code(
        """
import scp_zoo
import numpy as np

adata = scp_zoo.load("scope2_specht2021")
adata
"""
    ),
    md("## 1 · Export to .h5ad"),
    code(
        """
from pathlib import Path
out = Path("scope2_specht2021.h5ad")
adata.write_h5ad(out)
print(f"wrote {out} ({out.stat().st_size/1e6:.1f} MB)")
"""
    ),
    md("## 2 · Read back in scanpy and run a scverse step"),
    code(
        """
import scanpy as sc
ad2 = sc.read_h5ad("scope2_specht2021.h5ad")
print(ad2)

# scanpy works directly on the log-quantity X. PCA needs finite values;
# this protein matrix is complete, so PCA runs as-is.
if not np.isnan(ad2.X).any():
    sc.pp.pca(ad2, n_comps=10)
    sc.pp.neighbors(ad2)
    sc.tl.umap(ad2)
    print("computed PCA / neighbors / UMAP:", list(ad2.obsm.keys()))
else:
    print("matrix has NaNs; impute or subset before PCA (see scp-prep)")
"""
    ),
    md(
        """
## 3 · Handoff to scp-prep / scp-annotate

`scp-zoo` deliberately returns *raw, harmonized* data. The downstream packages
consume the exact same schema:

- **scp-prep** — filtering, normalization, batch correction, peptide→protein
  aggregation, imputation. It reads `layers['raw']` and the `uns['scp']`
  metadata, and shares `validate_scp_anndata` so a scp-zoo object is valid input
  with no glue code.
- **scp-annotate** — cell-type annotation on the prepped object.

A typical pipeline:

```python
import scp_zoo
from scp_prep import preprocess        # sibling package
from scp_annotate import annotate      # sibling package

adata = scp_zoo.load("scope2_specht2021_peptides")  # raw, harmonized
adata = preprocess(adata)                            # QC + normalize + aggregate
adata = annotate(adata)                              # cell types
```

Because every stage validates against the same schema, the contract is checked
at each boundary.
"""
    ),
    code(
        """
# The object already advertises that it is scp-prep-ready:
val = adata.uns["scp"]["validation"]
print("schema ok :", val["ok"])
print("warnings  :", val["warnings"] or "none")
print("raw layer :", "raw" in adata.layers)
"""
    ),
    md(
        """
## 4 · Bridge to/from the R `scpdata` package

`scpdata` (Vanderaa & Gatto) returns `QFeatures` objects. To bring one into
scp-zoo, export an assay + colData to CSV in R:

```r
library(scpdata); library(QFeatures)
qf <- leduc2022_pSCoPE()
write.csv(assay(qf[["proteins"]]),  "leduc_proteins.csv")    # proteins x cells
write.csv(as.data.frame(colData(qf)), "leduc_coldata.csv")   # cell metadata
```

then load with `scp_zoo.loaders.load_scpdata_csv(...)` (see the README). Going
the other way, any scp-zoo `.h5ad` is readable in R via
`zellkonverter::readH5AD()` → `SingleCellExperiment`.

This makes scp-zoo a drop-in Python/AnnData bridge for the existing R SCP
ecosystem.
"""
    ),
]

nbf.write(nb2, f"{OUT}/02_export_and_interop.ipynb")

print("wrote cookbook/01_browse_and_load.ipynb and cookbook/02_export_and_interop.ipynb")
