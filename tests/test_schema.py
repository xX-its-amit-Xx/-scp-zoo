import numpy as np
import pytest

from scp_zoo.schema import (
    SchemaError,
    missingness_stats,
    validate_scp_anndata,
)


def test_good_adata_passes(good_adata):
    result = validate_scp_anndata(good_adata)
    assert result.ok, result.report()
    assert result.errors == []


def test_missing_required_obs_column_fails(good_adata):
    del good_adata.obs["sample_id"]
    result = validate_scp_anndata(good_adata)
    assert not result.ok
    assert any("sample_id" in e for e in result.errors)


def test_missing_uns_block_fails(good_adata):
    del good_adata.uns["scp"]
    result = validate_scp_anndata(good_adata)
    assert not result.ok
    assert any("uns['scp']" in e for e in result.errors)


def test_nan_not_zero_violation_is_an_error(good_adata):
    """A zero-filled matrix with no NaNs must be flagged as a hard error."""
    X = good_adata.X.copy()
    X[np.isnan(X)] = 0.0  # WRONG: encode missing as zero
    # add many more zeros to exceed the 5% threshold
    X[:, 0] = 0.0
    good_adata.X = X
    result = validate_scp_anndata(good_adata)
    assert not result.ok
    assert any("NaN-not-zero" in e or "zero-filled" in e for e in result.errors)


def test_strict_raises(good_adata):
    del good_adata.obs["sample_id"]
    with pytest.raises(SchemaError):
        validate_scp_anndata(good_adata, strict=True)


def test_linear_scale_warns(good_adata):
    good_adata.X = good_adata.X * 0 + 1e6  # huge linear-looking values
    result = validate_scp_anndata(good_adata)
    assert any("linear intensity" in w for w in result.warnings)


def test_missingness_stats(good_adata):
    stats = missingness_stats(good_adata)
    assert stats["n_obs"] == 6
    assert stats["n_var"] == 4
    assert stats["n_missing"] == 2
    assert 0 < stats["missing_fraction"] < 1


def test_bool_protocol(good_adata):
    assert bool(validate_scp_anndata(good_adata)) is True
