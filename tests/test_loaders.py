import numpy as np
import pytest

from scp_zoo.loaders import (
    _find_rscript,
    build_anndata,
    load_long_format,
    load_processed_matrix,
    load_scpdata_rda,
)
from scp_zoo.schema import validate_scp_anndata


def test_processed_matrix_orientation_and_nan(proteins_x_cells_csv):
    adata = load_processed_matrix(
        proteins_x_cells_csv,
        acquisition="TMT",
        orientation="proteins_x_cells",
        id_col="protein",
        uns={
            "dataset": "demo",
            "citation": "x",
            "doi": "10.0/x",
            "license": "CC BY 4.0",
            "provenance": {"source": "test"},
        },
    )
    # 3 cells x 3 proteins
    assert adata.shape == (3, 3)
    assert list(adata.obs_names) == ["cellA", "cellB", "cellC"]
    assert list(adata.var_names) == ["P0", "P1", "P2"]
    # missing entries become NaN (NaN-not-zero), not 0
    assert np.isnan(adata.X).sum() == 2
    # raw layer holds linear values
    assert "raw" in adata.layers
    assert np.nanmax(adata.layers["raw"]) == 220.0
    # X is log2 of linear
    assert np.isclose(np.nanmax(adata.X), np.log2(220.0))


def test_processed_matrix_auto_orientation(proteins_x_cells_csv):
    adata = load_processed_matrix(
        proteins_x_cells_csv, acquisition="TMT", orientation="auto", id_col="protein"
    )
    # proteins(3 rows) >= cells(3 cols) -> transposed to cells x proteins
    assert adata.n_obs == 3 and adata.n_vars == 3


def test_long_format_pivot(long_format_tsv):
    adata = load_long_format(
        long_format_tsv,
        acquisition="DIA",
        uns={
            "dataset": "demo",
            "citation": "x",
            "doi": "10.0/x",
            "license": "CC BY 4.0",
            "provenance": {"source": "test"},
        },
    )
    # 3 runs (cells) x 2 proteins
    assert adata.shape == (3, 2)
    # c2/P1 was NaN in the report -> missing in the matrix
    df = adata.to_df()
    assert np.isnan(df.loc["c2", "P1"])
    assert "long_format_columns" in adata.uns["scp"]


def test_build_anndata_already_log_keeps_values():
    import pandas as pd

    mat = pd.DataFrame(
        {"P0": [1.0, 2.0], "P1": [np.nan, 3.0]}, index=["c0", "c1"]
    )
    adata = build_anndata(mat, acquisition="TMT", already_log=True)
    assert np.isnan(adata.X[0, 1])
    assert adata.X[1, 1] == 3.0
    # no raw layer when already_log
    assert "raw" not in adata.layers


def test_scpdata_rda_without_r_raises(tmp_path, monkeypatch):
    """When no R interpreter is available, the loader fails with a helpful hint."""
    import scp_zoo.loaders as L

    monkeypatch.setattr(L.shutil, "which", lambda *_a, **_k: None)
    monkeypatch.delenv("SCP_ZOO_RSCRIPT", raising=False)
    fake = tmp_path / "x.Rda"
    fake.write_bytes(b"not a real rda")
    with pytest.raises(RuntimeError, match="requires R"):
        load_scpdata_rda(fake, acquisition="DDA", assay="proteins")


def test_find_rscript_explicit(tmp_path):
    # an explicit, existing path is returned as-is
    exe = tmp_path / "Rscript"
    exe.write_text("#!/bin/sh\n")
    assert _find_rscript(str(exe)) == str(exe)


def test_safe_log2_maps_nonpositive_to_nan(proteins_x_cells_csv):
    import pandas as pd

    mat = pd.DataFrame({"P0": [0.0, -5.0, 8.0]}, index=["c0", "c1", "c2"])
    adata = build_anndata(mat, acquisition="TMT", already_log=False)
    assert np.isnan(adata.X[0, 0])  # 0 -> NaN
    assert np.isnan(adata.X[1, 0])  # negative -> NaN
    assert adata.X[2, 0] == 3.0     # log2(8) == 3
