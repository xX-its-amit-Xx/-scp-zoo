"""Resource guard for scp-zoo.

This module provides a single shared ``check_resources()`` helper plus a
download-size guard used before any dataset is fetched. The intent is to make
the library *safe by default* on shared or memory-constrained machines:
nothing in scp-zoo should silently spawn a fleet of threads, exhaust RAM, or
fill the disk with a multi-gigabyte download.

The same ``check_resources()`` contract is shared verbatim across the SCP repos
(scp-zoo / scp-prep / scp-annotate). See ``CLAUDE.md`` / ``AGENTS.md`` for the
rule that *every* entry point must call it.

Environment overrides (all optional):

- ``SCP_ZOO_MAX_THREADS``      cap worker threads (default: min(4, cpus-1)).
- ``SCP_ZOO_MEM_FRACTION``     max fraction of *available* RAM a job may target
                               before we warn/refuse (default: 0.5).
- ``SCP_ZOO_MIN_FREE_DISK_GB`` refuse downloads that would leave less than this
                               much free disk (default: 2.0 GB headroom).
- ``SCP_ZOO_ALLOW_OVERCOMMIT`` set to ``1`` to downgrade hard refusals to
                               warnings (escape hatch for power users / CI).
"""

from __future__ import annotations

import os
import shutil
import warnings
from dataclasses import dataclass

try:  # psutil is a hard dependency, but degrade gracefully if missing.
    import psutil
except Exception:  # pragma: no cover - psutil should always be present
    psutil = None  # type: ignore[assignment]


__all__ = [
    "ResourceError",
    "ResourceStatus",
    "check_resources",
    "check_download_size",
    "human_bytes",
]

# Conservative defaults; overridable via environment variables.
_DEFAULT_MEM_FRACTION = 0.5
_DEFAULT_MIN_FREE_DISK_GB = 2.0


class ResourceError(RuntimeError):
    """Raised when a requested operation would exceed safe resource limits."""


def _env_float(name: str, default: float) -> float:
    raw = os.environ.get(name)
    if raw is None or raw.strip() == "":
        return default
    try:
        return float(raw)
    except ValueError:
        warnings.warn(f"Ignoring invalid {name}={raw!r}; using {default}", stacklevel=2)
        return default


def _env_int(name: str, default: int) -> int:
    raw = os.environ.get(name)
    if raw is None or raw.strip() == "":
        return default
    try:
        return int(raw)
    except ValueError:
        warnings.warn(f"Ignoring invalid {name}={raw!r}; using {default}", stacklevel=2)
        return default


def _allow_overcommit() -> bool:
    return os.environ.get("SCP_ZOO_ALLOW_OVERCOMMIT", "") == "1"


def human_bytes(n: float) -> str:
    """Render a byte count as a short human-readable string."""
    step = 1024.0
    for unit in ("B", "KB", "MB", "GB", "TB"):
        if abs(n) < step:
            return f"{n:.1f} {unit}" if unit != "B" else f"{int(n)} B"
        n /= step
    return f"{n:.1f} PB"


@dataclass
class ResourceStatus:
    """Snapshot of the resource limits scp-zoo will honour for this process."""

    n_threads: int
    total_ram_gb: float
    available_ram_gb: float
    mem_fraction: float
    free_disk_gb: float
    min_free_disk_gb: float

    def summary(self) -> str:
        return (
            f"threads={self.n_threads}, "
            f"RAM {self.available_ram_gb:.1f}/{self.total_ram_gb:.1f} GB avail "
            f"(cap {self.mem_fraction:.0%}), "
            f"disk free {self.free_disk_gb:.1f} GB "
            f"(keep >= {self.min_free_disk_gb:.1f} GB)"
        )


def _cpu_count() -> int:
    if psutil is not None:
        try:
            n = psutil.cpu_count(logical=True)
            if n:
                return int(n)
        except Exception:  # pragma: no cover
            pass
    return os.cpu_count() or 1


def _available_ram_bytes() -> tuple[int, int]:
    """Return (total, available) RAM in bytes; (0, 0) if undeterminable."""
    if psutil is not None:
        try:
            vm = psutil.virtual_memory()
            return int(vm.total), int(vm.available)
        except Exception:  # pragma: no cover
            pass
    return 0, 0


def _free_disk_bytes(path: str | os.PathLike[str]) -> int:
    try:
        return int(shutil.disk_usage(os.fspath(path)).free)
    except Exception:  # pragma: no cover - path may not exist yet
        parent = os.path.dirname(os.path.abspath(os.fspath(path))) or "."
        try:
            return int(shutil.disk_usage(parent).free)
        except Exception:
            return 0


def check_resources(
    *,
    cache_dir: str | os.PathLike[str] | None = None,
    verbose: bool = False,
) -> ResourceStatus:
    """Inspect the machine and return the limits scp-zoo will honour.

    This is the single shared guard every public entry point calls before
    doing real work. It never *does* work itself; it just measures the
    environment and computes safe caps (thread count, memory fraction, disk
    headroom), emitting a warning if the machine is already under pressure.

    Parameters
    ----------
    cache_dir
        Directory whose filesystem free space should be reported. Defaults to
        the current working directory.
    verbose
        If True, print a one-line summary of the resolved limits.
    """
    cpus = _cpu_count()
    default_threads = max(1, min(4, cpus - 1))
    n_threads = max(1, _env_int("SCP_ZOO_MAX_THREADS", default_threads))

    total, available = _available_ram_bytes()
    mem_fraction = _env_float("SCP_ZOO_MEM_FRACTION", _DEFAULT_MEM_FRACTION)
    mem_fraction = min(max(mem_fraction, 0.05), 1.0)

    probe_dir = os.fspath(cache_dir) if cache_dir is not None else os.getcwd()
    free_disk = _free_disk_bytes(probe_dir)
    min_free_disk_gb = max(0.0, _env_float("SCP_ZOO_MIN_FREE_DISK_GB", _DEFAULT_MIN_FREE_DISK_GB))

    status = ResourceStatus(
        n_threads=n_threads,
        total_ram_gb=total / 1e9,
        available_ram_gb=available / 1e9,
        mem_fraction=mem_fraction,
        free_disk_gb=free_disk / 1e9,
        min_free_disk_gb=min_free_disk_gb,
    )

    # Warn (don't refuse) when the machine is already tight on memory/disk.
    if available and available / 1e9 < 1.0:
        warnings.warn(
            f"Low available RAM ({status.available_ram_gb:.1f} GB). "
            "Large datasets may fail to load.",
            stacklevel=2,
        )
    if free_disk and free_disk / 1e9 < min_free_disk_gb:
        warnings.warn(
            f"Low free disk ({status.free_disk_gb:.1f} GB, want "
            f">= {min_free_disk_gb:.1f} GB) at {probe_dir}.",
            stacklevel=2,
        )

    if verbose:
        print(f"[scp-zoo] resources: {status.summary()}")
    return status


def check_download_size(
    n_bytes: int | None,
    *,
    cache_dir: str | os.PathLike[str] | None = None,
    expansion_factor: float = 4.0,
    label: str = "dataset",
) -> ResourceStatus:
    """Guard a download/load against running the machine out of disk or RAM.

    Refuses (raises :class:`ResourceError`) when the *download itself* would not
    fit on disk with the configured headroom, or when the *in-memory* footprint
    (estimated as ``n_bytes * expansion_factor`` — text matrices expand when
    parsed into a dense float array) would exceed the allowed fraction of
    available RAM.

    Set ``SCP_ZOO_ALLOW_OVERCOMMIT=1`` to downgrade refusals to warnings.

    Parameters
    ----------
    n_bytes
        Expected on-disk size of the download in bytes. ``None`` means unknown
        (e.g. a server that does not send Content-Length); in that case we only
        check the static machine status and warn.
    cache_dir
        Destination directory (its filesystem is checked for free space).
    expansion_factor
        Multiplier from compressed/text on-disk bytes to peak in-RAM bytes.
    label
        Human-readable dataset name used in messages.
    """
    status = check_resources(cache_dir=cache_dir)
    overcommit = _allow_overcommit()

    def _fail(msg: str) -> None:
        if overcommit:
            warnings.warn(msg + " (overridden by SCP_ZOO_ALLOW_OVERCOMMIT=1)", stacklevel=2)
        else:
            raise ResourceError(
                msg + "\nSet SCP_ZOO_ALLOW_OVERCOMMIT=1 to proceed anyway, or free "
                "resources / point the cache at a larger disk."
            )

    if n_bytes is None:
        warnings.warn(
            f"Download size for {label!r} is unknown; cannot pre-check disk/RAM. "
            "Proceeding with streaming download.",
            stacklevel=2,
        )
        return status

    # --- Disk guard -----------------------------------------------------
    free_disk = status.free_disk_gb * 1e9
    needed_disk = n_bytes + status.min_free_disk_gb * 1e9
    if free_disk and free_disk < needed_disk:
        _fail(
            f"Downloading {label!r} ({human_bytes(n_bytes)}) would leave less than "
            f"{status.min_free_disk_gb:.1f} GB free on the cache disk "
            f"(currently {human_bytes(free_disk)} free)."
        )

    # --- RAM guard ------------------------------------------------------
    est_peak = n_bytes * max(1.0, expansion_factor)
    available = status.available_ram_gb * 1e9
    budget = available * status.mem_fraction
    if available and est_peak > budget:
        _fail(
            f"Loading {label!r} is estimated to need ~{human_bytes(est_peak)} of RAM "
            f"(~{expansion_factor:g}x the {human_bytes(n_bytes)} download), exceeding "
            f"the {status.mem_fraction:.0%} budget of {human_bytes(available)} "
            f"available RAM ({human_bytes(budget)})."
        )

    return status
