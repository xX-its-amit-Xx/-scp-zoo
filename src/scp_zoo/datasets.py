"""The scp-zoo dataset hub: ``load()``, ``list_datasets()``, ``info()``.

Datasets are described declaratively in :mod:`registry.yaml`. This module reads
that registry, downloads files with :mod:`pooch` (cached + checksum-verified),
applies the resource guard (:mod:`scp_zoo._resource`), dispatches to the right
loader in :mod:`scp_zoo.loaders`, and stamps standardized provenance into
``adata.uns['scp']`` so every returned object obeys the SCP schema.

Quick start
-----------
>>> import scp_zoo
>>> scp_zoo.list_datasets()              # doctest: +SKIP
>>> adata = scp_zoo.load("derks2022_plexdia")   # doctest: +SKIP
"""

from __future__ import annotations

import os
from dataclasses import dataclass, field
from functools import lru_cache
from pathlib import Path
from typing import Any

import pandas as pd
import pooch
import yaml

from . import __version__
from ._resource import check_download_size, check_resources, human_bytes
from .loaders import (
    load_long_format,
    load_processed_matrix,
    load_scpdata_csv,
    load_scpdata_rda,
)

__all__ = [
    "load",
    "list_datasets",
    "datasets_table",
    "info",
    "get_registry",
    "DatasetInfo",
    "cache_dir",
]

_REGISTRY_PATH = Path(__file__).with_name("registry.yaml")

_LOADER_DISPATCH = {
    "processed_matrix": load_processed_matrix,
    "long_format": load_long_format,
    "scpdata_csv": load_scpdata_csv,
    "scpdata_rda": load_scpdata_rda,
}


# --------------------------------------------------------------------------
# Registry
# --------------------------------------------------------------------------

@dataclass
class DatasetInfo:
    """A single registry entry, parsed."""

    name: str
    title: str
    acquisition: str
    description: str = ""
    citation: str = ""
    doi: str = ""
    license: str = ""
    homepage: str = ""
    approx_size_mb: float = 0.0
    files: dict[str, dict] = field(default_factory=dict)
    loader: dict[str, Any] = field(default_factory=dict)
    obs_defaults: dict[str, Any] = field(default_factory=dict)
    notes: str = ""

    @property
    def n_files(self) -> int:
        return len(self.files)

    def as_row(self) -> dict[str, Any]:
        return {
            "name": self.name,
            "acquisition": self.acquisition,
            "title": self.title,
            "approx_size_mb": self.approx_size_mb,
            "doi": self.doi,
            "license": self.license,
        }


@lru_cache(maxsize=1)
def get_registry() -> dict[str, DatasetInfo]:
    """Parse ``registry.yaml`` into ``{name: DatasetInfo}`` (cached)."""
    with open(_REGISTRY_PATH, encoding="utf-8") as fh:
        raw = yaml.safe_load(fh) or {}
    entries = raw.get("datasets", {})
    out: dict[str, DatasetInfo] = {}
    for name, body in entries.items():
        body = dict(body or {})
        out[name] = DatasetInfo(
            name=name,
            title=body.get("title", name),
            acquisition=body.get("acquisition", ""),
            description=body.get("description", ""),
            citation=body.get("citation", ""),
            doi=body.get("doi", ""),
            license=body.get("license", ""),
            homepage=body.get("homepage", ""),
            approx_size_mb=float(body.get("approx_size_mb", 0.0) or 0.0),
            files=body.get("files", {}) or {},
            loader=body.get("loader", {}) or {},
            obs_defaults=body.get("obs_defaults", {}) or {},
            notes=body.get("notes", ""),
        )
    return out


def list_datasets() -> list[str]:
    """Return the sorted list of registered dataset names."""
    return sorted(get_registry().keys())


def datasets_table() -> pd.DataFrame:
    """Return the registry as a tidy DataFrame (one row per dataset)."""
    reg = get_registry()
    rows = [reg[name].as_row() for name in sorted(reg)]
    return pd.DataFrame(rows)


def info(name: str) -> DatasetInfo:
    """Return the :class:`DatasetInfo` for ``name`` (raises KeyError if absent)."""
    reg = get_registry()
    if name not in reg:
        raise KeyError(
            f"unknown dataset {name!r}. Available: {', '.join(list_datasets())}"
        )
    return reg[name]


# --------------------------------------------------------------------------
# Download + cache
# --------------------------------------------------------------------------

def cache_dir() -> Path:
    """Return the scp-zoo pooch cache directory (honours ``SCP_ZOO_CACHE``)."""
    env = os.environ.get("SCP_ZOO_CACHE")
    if env:
        return Path(env)
    return Path(pooch.os_cache("scp-zoo"))


def _gdrive_url(url: str) -> str:
    """Normalize Google Drive links to a headless-downloadable form.

    Accepts ``https://drive.google.com/file/d/<ID>/view`` or a bare ``gdrive:<ID>``
    shorthand and returns the ``drive.usercontent.google.com/download`` form that
    works without a browser. Other URLs pass through unchanged.
    """
    if url.startswith("gdrive:"):
        file_id = url.split(":", 1)[1]
        return f"https://drive.usercontent.google.com/download?id={file_id}&export=download"
    if "drive.google.com/file/d/" in url:
        file_id = url.split("/file/d/", 1)[1].split("/", 1)[0]
        return f"https://drive.usercontent.google.com/download?id={file_id}&export=download"
    return url


def _fetch(spec: dict, *, label: str, cache: Path, downloader) -> Path:
    """Download one file described by a registry ``files`` entry, return path."""
    url = _gdrive_url(spec["url"])
    known_hash = spec.get("known_hash")  # may be None (unpinned) -- pooch warns
    fname = spec.get("fname")
    path = pooch.retrieve(
        url=url,
        known_hash=known_hash,
        fname=fname,
        path=str(cache),
        downloader=downloader,
        progressbar=False,
    )
    return Path(path)


def _estimate_bytes(ds: DatasetInfo) -> int | None:
    if ds.approx_size_mb:
        return int(ds.approx_size_mb * 1e6)
    return None


# --------------------------------------------------------------------------
# load()
# --------------------------------------------------------------------------

def load(
    name: str,
    *,
    validate: bool = True,
    force_download: bool = False,
    cache: str | os.PathLike[str] | None = None,
):
    """Load a registered SCP dataset as a standardized AnnData.

    Parameters
    ----------
    name
        A dataset name from :func:`list_datasets` (e.g. ``"derks2022_plexdia"``).
    validate
        If True (default), run :func:`scp_zoo.schema.validate_scp_anndata` and
        attach the result to ``adata.uns['scp']['validation']``.
    force_download
        Re-download even if a cached, checksum-matching copy exists.
    cache
        Override the cache directory (defaults to :func:`cache_dir`).

    Returns
    -------
    anndata.AnnData
        Cells x proteins, ``X`` = log quantities, ``NaN`` = non-detected,
        provenance in ``uns['scp']``.
    """
    ds = info(name)
    cache_path = Path(cache) if cache is not None else cache_dir()
    cache_path.mkdir(parents=True, exist_ok=True)

    # --- resource guard: refuse/stream if the download would blow disk/RAM ---
    check_download_size(
        _estimate_bytes(ds),
        cache_dir=cache_path,
        label=name,
    )

    downloader = pooch.HTTPDownloader(
        headers={"User-Agent": "scp-zoo/" + __version__},
        timeout=300,
    )

    if force_download:
        for spec in ds.files.values():
            fname = spec.get("fname")
            if fname:
                target = cache_path / fname
                if target.exists():
                    target.unlink()

    # --- download every declared file ---
    paths: dict[str, Path] = {}
    for role, spec in ds.files.items():
        paths[role] = _fetch(spec, label=f"{name}:{role}", cache=cache_path, downloader=downloader)

    if "matrix" not in paths:
        raise ValueError(f"dataset {name!r} has no 'matrix' file in its registry entry")

    # --- dispatch to the loader ---
    loader_cfg = dict(ds.loader)
    kind = loader_cfg.pop("kind", "processed_matrix")
    loader_fn = _LOADER_DISPATCH.get(kind)
    if loader_fn is None:
        raise ValueError(f"unknown loader kind {kind!r} for dataset {name!r}")

    provenance = _build_provenance(ds, paths)
    kwargs: dict[str, Any] = dict(loader_cfg)
    kwargs.setdefault("acquisition", ds.acquisition)
    kwargs["uns"] = provenance

    # Wire metadata file into the loader, if present.
    # scpdata_rda carries its own colData inside the .Rda (no metadata file).
    if kind == "scpdata_rda":
        adata = loader_fn(str(paths["matrix"]), **kwargs)
    elif "metadata" in paths:
        if kind == "scpdata_csv":
            adata = loader_fn(str(paths["matrix"]), str(paths["metadata"]), **kwargs)
        else:
            kwargs.setdefault("metadata", str(paths["metadata"]))
            adata = loader_fn(str(paths["matrix"]), **kwargs)
    else:
        adata = loader_fn(str(paths["matrix"]), **kwargs)

    # --- stamp constant obs columns (dataset id, etc.) ---
    for col, value in ds.obs_defaults.items():
        adata.obs[col] = value
    if "dataset" not in adata.obs.columns:
        adata.obs["dataset"] = name

    # --- final provenance now that we know the shape ---
    adata.uns["scp"]["n_obs"] = int(adata.n_obs)
    adata.uns["scp"]["n_vars"] = int(adata.n_vars)

    if validate:
        from .schema import validate_scp_anndata

        result = validate_scp_anndata(adata)
        adata.uns["scp"]["validation"] = {
            "ok": bool(result.ok),
            "errors": list(result.errors),
            "warnings": list(result.warnings),
            "stats": result.stats,
        }
    return adata


def _build_provenance(ds: DatasetInfo, paths: dict[str, Path]) -> dict:
    """Assemble the ``uns['scp']`` provenance block from a registry entry."""
    return {
        "dataset": ds.name,
        "title": ds.title,
        "acquisition": ds.acquisition,
        "description": ds.description,
        "citation": ds.citation,
        "doi": ds.doi,
        "license": ds.license,
        "homepage": ds.homepage,
        "provenance": {
            "source": "scp-zoo registry",
            "scp_zoo_version": __version__,
            "files": {role: str(p) for role, p in paths.items()},
            "urls": {role: ds.files[role].get("url") for role in ds.files},
            "checksums": {role: ds.files[role].get("known_hash") for role in ds.files},
        },
    }
