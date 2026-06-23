"""scp-zoo: load published single-cell proteomics (SCP) datasets as AnnData.

A dataset hub for mass-spectrometry single-cell proteomics. Every dataset is
returned as a standardized scverse :class:`anndata.AnnData`:

- ``X``       : log-scale quantities (``NaN`` = non-detected, never ``0``)
- ``layers``  : ``raw`` / ``norm`` linear values (same NaN convention)
- ``obs``     : harmonized per-cell metadata
- ``var``     : per-protein metadata
- ``uns['scp']`` : acquisition type, provenance, citation, license

Examples
--------
>>> import scp_zoo
>>> scp_zoo.list_datasets()                       # doctest: +SKIP
>>> adata = scp_zoo.load("derks2022_plexdia")     # doctest: +SKIP
>>> scp_zoo.validate_scp_anndata(adata).ok        # doctest: +SKIP
True
"""

from __future__ import annotations

__version__ = "0.1.0"

from ._resource import check_resources, check_download_size, ResourceError
from .datasets import (
    DatasetInfo,
    cache_dir,
    datasets_table,
    get_registry,
    info,
    list_datasets,
    load,
)
from .schema import (
    SchemaError,
    ValidationResult,
    missingness_stats,
    validate_scp_anndata,
)

__all__ = [
    "__version__",
    # hub
    "load",
    "list_datasets",
    "datasets_table",
    "info",
    "get_registry",
    "DatasetInfo",
    "cache_dir",
    # schema
    "validate_scp_anndata",
    "missingness_stats",
    "ValidationResult",
    "SchemaError",
    # resource guard
    "check_resources",
    "check_download_size",
    "ResourceError",
]
