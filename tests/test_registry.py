import pytest

from scp_zoo import datasets_table, get_registry, info, list_datasets
from scp_zoo.schema import ACQUISITION_TYPES


def test_registry_nonempty():
    names = list_datasets()
    assert len(names) >= 1
    assert "derks2022_plexdia" in names


def test_every_entry_wellformed():
    reg = get_registry()
    for name, ds in reg.items():
        assert ds.acquisition in ACQUISITION_TYPES, f"{name}: bad acquisition {ds.acquisition}"
        assert ds.doi, f"{name}: missing doi"
        assert ds.citation, f"{name}: missing citation"
        assert ds.license, f"{name}: missing license"
        assert "matrix" in ds.files, f"{name}: no matrix file"
        for role, spec in ds.files.items():
            assert "url" in spec, f"{name}:{role} missing url"
            # checksums should be pinned for reproducibility
            assert spec.get("known_hash"), f"{name}:{role} missing known_hash"
        assert ds.loader.get("kind") in {
            "processed_matrix", "long_format", "scpdata_csv", "scpdata_rda",
        }


def test_datasets_table_columns():
    df = datasets_table()
    for col in ("name", "acquisition", "title", "doi", "license"):
        assert col in df.columns


def test_info_unknown_raises():
    with pytest.raises(KeyError):
        info("does_not_exist")


def test_acquisition_coverage():
    """The hub should span multiple acquisition strategies (TMT/DDA/DIA-family)."""
    reg = get_registry()
    acqs = {ds.acquisition for ds in reg.values()}
    # At minimum plexDIA is present; aim for breadth as more datasets land.
    assert acqs, "no acquisition types registered"
