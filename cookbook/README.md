# scp-zoo cookbook

Executed, rendered notebooks demonstrating scp-zoo on **real** SCP data.

| notebook | what it shows |
|----------|---------------|
| [`01_browse_and_load.ipynb`](01_browse_and_load.ipynb) | `list_datasets()`, load real SCoPE2 (TMT), plexDIA, and pSCoPE (DDA) data, validate the schema, print missingness stats |
| [`02_export_and_interop.ipynb`](02_export_and_interop.ipynb) | export to `.h5ad`, reload in scanpy + PCA/UMAP, hand off to scp-prep / scp-annotate, bridge to/from R `scpdata` |

Artifacts committed here:

- `scope2_specht2021.h5ad` — a sample standardized SCP AnnData (TMT) written by notebook 02.
- `leduc2022_pscope.h5ad` — a sample standardized SCP AnnData (DDA, 1543 cells × 2844
  proteins) extracted end-to-end from the R `scpdata` QFeatures object, so users
  **without R** can still work with this dataset directly.
- [`datasets_table.md`](datasets_table.md) / [`datasets_table.csv`](datasets_table.csv) — the registered-dataset table.

## Re-running

```bash
pip install -e ".[dev]"
python cookbook/_build_notebooks.py          # regenerate notebook source
python - <<'PY'                              # execute in place
import nbformat, os
from nbconvert.preprocessors import ExecutePreprocessor
os.chdir("cookbook")
for p in ["01_browse_and_load.ipynb", "02_export_and_interop.ipynb"]:
    nb = nbformat.read(p, as_version=4)
    ExecutePreprocessor(timeout=900).preprocess(nb, {"metadata": {"path": "."}})
    nbformat.write(nb, p)
PY
```

> The `leduc2022_pscope` cell needs **R** (an `Rscript` on PATH); it skips
> gracefully if R is absent. The other datasets are plain-text and need nothing
> extra. Downloads are cached under `SCP_ZOO_CACHE` (or the pooch default).
