# AGENTS.md — scp-zoo

> Mirrors `CLAUDE.md` so every agent tool reads the same rules. Edit both together.

Guidance for AI coding agents (Claude Code and others) working in this repo.
This file is shared, verbatim where marked, across the SCP toolkit repos
(**scp-zoo**, **scp-prep**, **scp-annotate**) so that the same invariants hold
everywhere.

## What this package is

`scp-zoo` is a dataset hub: it loads **published mass-spec single-cell
proteomics (SCP)** datasets into **standardized scverse AnnData** objects with a
harmonized schema. It is the Python/AnnData analogue of the R `scpdata` package.

## The standardized SCP AnnData schema (do not break this)

Every object returned by `scp_zoo.load(...)` MUST satisfy
`scp_zoo.schema.validate_scp_anndata`:

- `adata.X` — **log-scale quantities**. **Non-detected values are `NaN`, never
  `0`.** This is the single most important rule (see below).
- `adata.layers["raw"]` / `["norm"]` — optional linear values, same NaN rule.
- `adata.obs` — per-cell metadata; required `sample_id`; recommended
  `cell_type`, `batch`, `channel`, `dataset`.
- `adata.var` — per-protein metadata; required `protein_id`.
- `adata.uns["scp"]` — `dataset`, `acquisition`, `citation`, `doi`, `license`,
  `provenance`.

### NaN-not-zero (non-negotiable)

In MS proteomics a missing measurement and a measured zero are different facts.
**Always encode non-detected proteins as `NaN`.** Filling missing values with
`0` silently corrupts means, correlations, and PCA. The schema validator
actively rejects zero-filled matrices. Never "fix" a failing validation by
zeroing NaNs.

## RESOURCE GUARD RULE (verbatim — shared across scp-zoo / scp-prep / scp-annotate)

> Every public entry point and every CLI command MUST call
> `scp_zoo._resource.check_resources()` before doing real work, and any code
> path that downloads or loads a dataset MUST call
> `scp_zoo._resource.check_download_size(...)` before fetching. These guards
> measure CPU, RAM, and free disk, cap thread usage, and **refuse (or stream)
> downloads that would exceed safe disk/RAM limits**. Do not bypass them, do not
> spawn unbounded threads/processes, and do not load a dataset into memory
> without a size estimate. The escape hatch for power users is the
> `SCP_ZOO_ALLOW_OVERCOMMIT=1` environment variable — never hard-code a bypass.

Relevant environment variables: `SCP_ZOO_MAX_THREADS`, `SCP_ZOO_MEM_FRACTION`,
`SCP_ZOO_MIN_FREE_DISK_GB`, `SCP_ZOO_ALLOW_OVERCOMMIT`, `SCP_ZOO_CACHE`.

## Downloads

- Use **pooch** with a pinned `known_hash` (sha256) for every registry file.
  Reproducibility depends on it; tests assert that every entry is pinned.
- Datasets are declared **only** in `src/scp_zoo/registry.yaml`. To add one, add
  a registry entry — do not hard-code URLs in Python.
- Many SCP datasets are distributed via Google Drive. Use the `gdrive:<ID>`
  shorthand (or a `drive.google.com/file/d/<ID>` URL); `datasets._gdrive_url`
  normalizes it to a headless-downloadable form. Folder-shared Drive files are
  NOT headlessly downloadable — prefer individually-shared files, MassIVE/PRIDE
  HTTPS, or Zenodo.

## Conventions

- Python ≥ 3.11, `src/` layout, type hints, NumPy-style docstrings.
- Keep loaders pure (file path → AnnData); keep download/caching in
  `datasets.py`.
- Run `pytest -m "not network"` for the fast suite; `-m network` hits the real
  download. Add a test with any new loader or registry entry.
- Real, incremental commits. Conventional, descriptive messages.

## Layout

```
src/scp_zoo/
  _resource.py   resource guard (shared contract)
  schema.py      validate_scp_anndata (shared with scp-prep)
  loaders.py     format -> AnnData
  datasets.py    registry-driven load()/list_datasets()
  registry.yaml  one entry per dataset
  cli.py         scp-zoo CLI
cookbook/        executed notebooks + sample outputs
tests/           pytest suite (+ network smoke test)
```
