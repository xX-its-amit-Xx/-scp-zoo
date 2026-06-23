import pytest

from scp_zoo._resource import (
    ResourceError,
    check_download_size,
    check_resources,
    human_bytes,
)


def test_check_resources_returns_status():
    status = check_resources()
    assert status.n_threads >= 1
    assert status.mem_fraction > 0
    assert "threads=" in status.summary()


def test_human_bytes():
    assert human_bytes(512) == "512 B"
    assert human_bytes(1536).endswith("KB")
    assert human_bytes(5 * 1024**3).endswith("GB")


def test_thread_cap_env(monkeypatch):
    monkeypatch.setenv("SCP_ZOO_MAX_THREADS", "2")
    assert check_resources().n_threads == 2


def test_download_size_unknown_warns(tmp_path):
    with pytest.warns(UserWarning):
        check_download_size(None, cache_dir=tmp_path, label="demo")


def test_download_size_refuses_huge_ram(tmp_path, monkeypatch):
    # A petabyte-ish download must be refused on RAM grounds.
    monkeypatch.delenv("SCP_ZOO_ALLOW_OVERCOMMIT", raising=False)
    with pytest.raises(ResourceError):
        check_download_size(10**15, cache_dir=tmp_path, label="huge")


def test_download_size_overcommit_downgrades_to_warning(tmp_path, monkeypatch):
    monkeypatch.setenv("SCP_ZOO_ALLOW_OVERCOMMIT", "1")
    with pytest.warns(UserWarning):
        check_download_size(10**15, cache_dir=tmp_path, label="huge")


def test_download_size_small_ok(tmp_path):
    # A tiny download should pass without raising.
    status = check_download_size(1024, cache_dir=tmp_path, label="tiny")
    assert status.n_threads >= 1
