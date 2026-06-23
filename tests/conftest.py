import numpy as np
import pandas as pd
import pytest
from anndata import AnnData


@pytest.fixture
def good_adata():
    """A small, schema-conformant SCP AnnData (cells x proteins, log + NaNs)."""
    rng = np.random.default_rng(0)
    X = rng.normal(0, 1, size=(6, 4))
    # introduce missingness as NaN (non-detected)
    X[0, 1] = np.nan
    X[3, 2] = np.nan
    obs = pd.DataFrame(
        {
            "sample_id": [f"cell{i}" for i in range(6)],
            "cell_type": ["A", "A", "B", "B", "C", "C"],
            "batch": ["b1"] * 3 + ["b2"] * 3,
            "channel": list("123456"),
            "dataset": ["demo"] * 6,
        },
        index=[f"cell{i}" for i in range(6)],
    )
    var = pd.DataFrame(
        {"protein_id": [f"P{i}" for i in range(4)]},
        index=[f"P{i}" for i in range(4)],
    )
    adata = AnnData(X=X, obs=obs, var=var)
    adata.uns["scp"] = {
        "dataset": "demo",
        "acquisition": "TMT",
        "citation": "Demo et al. 2024",
        "doi": "10.0000/demo",
        "license": "CC BY 4.0",
        "provenance": {"source": "test"},
    }
    return adata


@pytest.fixture
def proteins_x_cells_csv(tmp_path):
    """A proteins x cells CSV with linear intensities and blank (missing) cells."""
    path = tmp_path / "proteins.csv"
    df = pd.DataFrame(
        {
            "protein": ["P0", "P1", "P2"],
            "cellA": [100.0, 200.0, np.nan],
            "cellB": [150.0, np.nan, 50.0],
            "cellC": [120.0, 220.0, 80.0],
        }
    )
    df.to_csv(path, index=False)
    return path


@pytest.fixture
def long_format_tsv(tmp_path):
    """A DIA-NN-like long-format report."""
    path = tmp_path / "report.tsv"
    df = pd.DataFrame(
        {
            "Run": ["c1", "c1", "c2", "c2", "c3"],
            "Protein.Group": ["P0", "P1", "P0", "P1", "P0"],
            "PG.MaxLFQ": [1000.0, 2000.0, 1100.0, np.nan, 900.0],
        }
    )
    df.to_csv(path, sep="\t", index=False)
    return path
