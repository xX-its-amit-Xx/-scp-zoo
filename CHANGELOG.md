# Changelog

All notable changes to scp-zoo are documented here. The format is based on
[Keep a Changelog](https://keepachangelog.com/) and the project follows
semantic versioning.

## [Unreleased]

## [0.1.0] — 2026-06-23

Initial release for the scverse × SCP hackathon (Vienna, Sept 2026), Task 1
(Curation of Datasets).

### Added
- Standardized scverse **AnnData schema** for single-cell proteomics with the
  **NaN-not-zero** invariant (`scp_zoo.schema.validate_scp_anndata`), shared
  with `scp-prep`.
- **Resource guard** (`scp_zoo._resource`): shared `check_resources()` plus a
  `check_download_size()` disk/RAM guard that refuses or streams oversized
  downloads. Tunable via `SCP_ZOO_*` environment variables.
- **Generic loaders** (`scp_zoo.loaders`): processed CSV/TSV matrices,
  MaxQuant/DIA-NN long format, and `scpdata` CSV exports → AnnData.
- **Dataset hub** (`scp_zoo.datasets`): registry-driven `load()`,
  `list_datasets()`, `datasets_table()`, `info()`, with pooch caching and
  checksum verification.
- **CLI**: `scp-zoo list | info | get | resources | validate`.
- **Registry** (`registry.yaml`) of real published datasets spanning TMT, DDA,
  and DIA/plexDIA acquisition.
- **Cookbook** notebooks: browse & load real data; export to `.h5ad` and hand
  off to scanpy / scp-prep / scp-annotate.
- **Tests** + GitHub Actions CI (fast suite + a registered-dataset network
  smoke test).
- Documentation of the bridge from the R `scpdata` package.

[Unreleased]: https://github.com/scverse-scp/scp-zoo/compare/v0.1.0...HEAD
[0.1.0]: https://github.com/scverse-scp/scp-zoo/releases/tag/v0.1.0
