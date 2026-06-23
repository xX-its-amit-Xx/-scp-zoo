# scp-zoo

**A dataset hub for mass-spec single-cell proteomics (SCP), in scverse AnnData.**

`scp-zoo` gives you a one-liner to load published single-cell proteomics
datasets as standardized [AnnData](https://anndata.readthedocs.io/) objects with
a harmonized `obs`/`var`/`uns` schema — the Python/AnnData analogue of the R
[`scpdata`](https://github.com/UCLouvain-CBIO/scpdata) package.

```python
import scp_zoo

scp_zoo.list_datasets()
# ['derks2022_plexdia', 'scope2_specht2021', 'scope2_specht2021_peptides']

adata = scp_zoo.load("scope2_specht2021")          # downloads (cached), validates
adata                                                # AnnData: cells × proteins
```

Built for the **scverse × SCP hackathon (Vienna, Sept 2026), Task 1 — Curation
of Datasets**, whose goal is to establish AnnData as the main object for SCP
benchmarking.

---

## Why

The R `scpdata` package (Vanderaa & Gatto) curates SCP datasets, but it is
R/Bioconductor and returns `QFeatures` objects. There is no clean Python/AnnData
equivalent. `scp-zoo` fills that gap: every team gets real SCP data in AnnData
with a single function call and an identical schema across datasets, so loaders,
preprocessing (`scp-prep`), and annotation (`scp-annotate`) all agree.

## Install

```bash
pip install -e .            # from a checkout
pip install -e ".[interop]" # + scanpy for the interop cookbook
pip install -e ".[dev]"     # + test/jupyter tooling
```

Requires Python ≥ 3.11. Core deps: `anndata`, `numpy`, `pandas`, `requests`,
`pooch`, `typer`, `pyyaml`, `psutil`.

## Runs out of the box

```bash
scp-zoo list                          # browse the registry
scp-zoo info scope2_specht2021        # provenance, citation, license, files
scp-zoo get scope2_specht2021 -o scope2.h5ad   # download + convert to .h5ad
scp-zoo validate scope2.h5ad          # check it against the SCP schema
scp-zoo resources                     # show the resource limits on this machine
```

```python
import scp_zoo, scanpy as sc
adata = scp_zoo.load("scope2_specht2021_peptides")
print(scp_zoo.validate_scp_anndata(adata).report())
sc.pp.pca(adata)                      # straight into the scverse stack
```

Downloads are cached and checksum-verified (via `pooch`), so the second call is
instant and reproducible.

## The standardized SCP AnnData schema

Every object returned by `scp_zoo.load(...)` satisfies
`scp_zoo.validate_scp_anndata`:

| slot | contents |
|------|----------|
| `adata.X` | **log-scale quantities** (`NaN` = non-detected, **never `0`**) |
| `adata.layers["raw"]` / `["norm"]` | optional linear values (same NaN rule) |
| `adata.obs` | per-cell metadata. Required: `sample_id`. Recommended: `cell_type`, `batch`, `channel`, `dataset` |
| `adata.var` | per-protein metadata. Required: `protein_id` |
| `adata.uns["scp"]` | `dataset`, `acquisition`, `citation`, `doi`, `license`, `provenance` (+ a `validation` report) |

### NaN-not-zero

In mass-spec proteomics, a **missing measurement** and a **measured zero** are
different facts. `scp-zoo` always encodes non-detected proteins as `NaN`.
Zero-filling silently corrupts means, correlations, and PCA — so the validator
**rejects zero-filled matrices** as a hard error. This invariant is shared with
`scp-prep`.

## Registered datasets

Real, published datasets spanning isobaric DDA (TMT), prioritized DDA, and
multiplexed-DIA (plexDIA) acquisition:

| name | acquisition | description | size | DOI / license |
|------|-------------|-------------|------|---------------|
| `scope2_specht2021` | TMT | SCoPE2 monocytes/macrophages, protein × sample matrix (log2 relative) | 6.3 MB | [10.1186/s13059-021-02267-5](https://doi.org/10.1186/s13059-021-02267-5) · CC BY 4.0 |
| `scope2_specht2021_peptides` | TMT | SCoPE2 single cells, peptide × cell matrix (~52% missing — great for QC) | 3.1 MB | [10.1186/s13059-021-02267-5](https://doi.org/10.1186/s13059-021-02267-5) · CC BY 4.0 |
| `leduc2022_pscope` | DDA | pSCoPE / nPOP single cells (TMT-18, prioritized DDA), protein × cell matrix with rich metadata | 270 MB † | [10.1186/s13059-022-02817-5](https://doi.org/10.1186/s13059-022-02817-5) · CC BY 4.0 |
| `derks2022_plexdia` | plexDIA | plexDIA (mTRAQ-3) single cells, protein × cell matrix (log2 relative) | 4.5 MB | [10.1038/s41587-022-01389-w](https://doi.org/10.1038/s41587-022-01389-w) · CC BY 4.0 |

† `leduc2022_pscope` is sourced from the Bioconductor **`scpdata`** QFeatures
object (the only stable headless mirror) and needs **R** at load time — an
`Rscript` on `PATH` or `SCP_ZOO_RSCRIPT`; base R + `S4Vectors` suffice, the full
QFeatures stack is *not* required. Without R, use the documented
[`load_scpdata_csv` bridge](#bridge-from-r-scpdata). The other three datasets are
plain-text and load with no extra dependencies.

Provenance, source URLs, and checksums for every file live in
[`src/scp_zoo/registry.yaml`](src/scp_zoo/registry.yaml) and are stamped into
`adata.uns["scp"]["provenance"]`. Data are redistributed from the authors'
public deposits; please **cite the original papers** (see `scp-zoo info <name>`).

> Note on missingness: the Slavov-lab *protein* matrices are distributed
> collapsed and imputed (complete). For the characteristic SCP missingness, load
> the peptide-level `scope2_specht2021_peptides` matrix.

## Loaders

Three input shapes cover almost every published SCP dataset
([`scp_zoo.loaders`](src/scp_zoo/loaders.py)):

- `load_processed_matrix` — a proteins × cells (or cells × proteins) CSV/TSV.
- `load_long_format` — MaxQuant `evidence.txt` / DIA-NN `report.tsv` long format,
  pivoted to a cell × protein matrix (column names auto-detected).
- `load_scpdata_csv` — a CSV export of an R `scpdata` / `QFeatures` assay.

All produce schema-conformant AnnData (log `X`, `NaN` for missing, linear values
in `layers["raw"]`).

## Resource guard

`scp-zoo` is safe by default on shared / constrained machines. Every entry point
calls `scp_zoo._resource.check_resources()`, and every download calls
`check_download_size()`, which **refuses or streams** downloads that would blow
past free-disk or RAM limits.

| env var | effect |
|---------|--------|
| `SCP_ZOO_MAX_THREADS` | cap worker threads |
| `SCP_ZOO_MEM_FRACTION` | max fraction of available RAM a load may target (default 0.5) |
| `SCP_ZOO_MIN_FREE_DISK_GB` | disk headroom to preserve (default 2 GB) |
| `SCP_ZOO_ALLOW_OVERCOMMIT=1` | downgrade hard refusals to warnings |
| `SCP_ZOO_CACHE` | override the pooch cache directory |

## Bridge from R `scpdata`

`scpdata` returns `QFeatures` objects. To bring one into `scp-zoo`, export an
assay + its colData to CSV in R, then load with `load_scpdata_csv`:

```r
# R
library(scpdata)
library(QFeatures)
qf <- leduc2022_pSCoPE()                       # a QFeatures object
assayName <- "proteins"                          # pick the protein assay
write.csv(assay(qf[[assayName]]),  "leduc_proteins.csv")   # proteins × cells
write.csv(as.data.frame(colData(qf)), "leduc_coldata.csv") # cell metadata
```

```python
# Python
from scp_zoo.loaders import load_scpdata_csv
adata = load_scpdata_csv(
    "leduc_proteins.csv", "leduc_coldata.csv",
    acquisition="DDA",
    uns={"dataset": "leduc2022_pSCoPE", "citation": "Leduc et al. 2022",
         "doi": "10.1186/s13059-022-02817-5", "license": "CC BY 4.0",
         "provenance": {"source": "scpdata export"}},
)
```

Conversely, any `scp-zoo` AnnData round-trips to `.h5ad` and can be read back in
R via `zellkonverter::readH5AD()` → `SingleCellExperiment`.

## Downstream use

```python
import scp_zoo, scanpy as sc
adata = scp_zoo.load("scope2_specht2021")
adata.write_h5ad("scope2.h5ad")     # hand off to scp-prep / scp-annotate / scanpy
sc.pp.neighbors(adata); sc.tl.umap(adata)
```

See the [cookbook](cookbook/):

- `01_browse_and_load.ipynb` — list, load real data, validate, missingness stats.
- `02_export_and_interop.ipynb` — `.h5ad` export, scanpy, and the scp-prep /
  scp-annotate handoff.

## Development

```bash
pip install -e ".[dev]"
pytest -m "not network"     # fast suite
pytest -m network           # downloads a small real dataset (smoke test)
```

CI ([`.github/workflows/ci.yml`](.github/workflows/ci.yml)) runs the fast suite
on Python 3.11/3.12 plus a registered-dataset network smoke test.

See [`CLAUDE.md`](CLAUDE.md) / [`AGENTS.md`](AGENTS.md) for contributor and
agent guidance (the schema contract and the resource-guard rule).

## License

[GNU GPL v3.0](LICENSE). Dataset *contents* remain under their original licenses
(see each registry entry); cite the original publications.
