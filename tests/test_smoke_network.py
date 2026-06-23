"""Network smoke test: actually download a small registered dataset.

Marked ``network`` so it can be deselected offline with ``-m 'not network'``.
CI runs this against the smallest registered dataset to prove the end-to-end
path (download -> checksum -> loader -> schema) works on real data.
"""

import os

import numpy as np
import pytest

import scp_zoo

pytestmark = pytest.mark.network

SMOKE_DATASET = os.environ.get("SCP_ZOO_SMOKE_DATASET", "derks2022_plexdia")


def test_load_real_dataset(tmp_path):
    adata = scp_zoo.load(SMOKE_DATASET, cache=tmp_path)
    assert adata.n_obs > 0 and adata.n_vars > 0
    # schema validation result is attached
    val = adata.uns["scp"]["validation"]
    assert val["ok"], val
    # X is float and log-scale-ish (no absurd linear magnitudes)
    assert np.issubdtype(adata.X.dtype, np.floating)
    assert np.nanmax(adata.X) < 1e3
    # provenance is populated
    assert adata.uns["scp"]["doi"]
    assert adata.uns["scp"]["license"]


def test_roundtrip_h5ad(tmp_path):
    adata = scp_zoo.load(SMOKE_DATASET, cache=tmp_path)
    out = tmp_path / "out.h5ad"
    adata.write_h5ad(out)
    import anndata as ad

    reloaded = ad.read_h5ad(out)
    assert reloaded.shape == adata.shape
    assert scp_zoo.validate_scp_anndata(reloaded).ok
