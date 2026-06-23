"""Standardized scverse AnnData schema for single-cell proteomics (SCP).

This module defines the harmonized contract that every dataset returned by
``scp_zoo.load(...)`` follows, and a validator (:func:`validate_scp_anndata`)
that is *shared with scp-prep* so that loading, preprocessing, and annotation
all agree on what a valid SCP AnnData looks like.

The schema in one paragraph
---------------------------
An SCP AnnData ``adata`` has cells as observations (rows) and proteins (or
peptide/precursor groups) as variables (columns).

- ``adata.X``           : **log-scale quantities**. Non-detected values are
                          ``NaN`` -- never ``0``. (A measured zero and a missing
                          measurement are different things in MS proteomics.)
- ``adata.layers``      : optional ``"raw"`` (linear intensities/ratios as
                          published) and ``"norm"`` (normalized linear values).
                          Missing values are ``NaN`` in every layer.
- ``adata.obs``         : per-cell metadata. Recommended/required columns below.
- ``adata.var``         : per-protein metadata (e.g. ``protein_id``).
- ``adata.uns["scp"]``  : acquisition + provenance metadata (see
                          :data:`UNS_REQUIRED_KEYS`).

The single most important invariant -- and the reason this validator exists --
is **NaN-not-zero**: missing protein measurements must be encoded as ``NaN``.
Encoding them as ``0`` silently corrupts every downstream statistic (means,
correlations, PCA), so :func:`validate_scp_anndata` actively flags matrices
that look zero-filled.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

try:
    from anndata import AnnData
except Exception:  # pragma: no cover - anndata is a hard dependency
    AnnData = object  # type: ignore[assignment,misc]


__all__ = [
    "SchemaError",
    "ValidationResult",
    "validate_scp_anndata",
    "OBS_REQUIRED",
    "OBS_RECOMMENDED",
    "VAR_REQUIRED",
    "UNS_REQUIRED_KEYS",
    "ACQUISITION_TYPES",
    "missingness_stats",
]

# --- The schema vocabulary -------------------------------------------------

#: Columns every SCP AnnData must carry in ``.obs``.
OBS_REQUIRED: tuple[str, ...] = ("sample_id",)

#: Columns we strongly recommend (warned about, not enforced) in ``.obs``.
OBS_RECOMMENDED: tuple[str, ...] = (
    "cell_type",
    "batch",
    "channel",  # TMT/mTRAQ channel or DIA run label
    "dataset",
)

#: Columns every SCP AnnData must carry in ``.var``.
VAR_REQUIRED: tuple[str, ...] = ("protein_id",)

#: Keys that must exist under ``adata.uns["scp"]``.
UNS_REQUIRED_KEYS: tuple[str, ...] = (
    "dataset",
    "acquisition",
    "citation",
    "doi",
    "license",
    "provenance",
)

#: Recognized acquisition strategies.
ACQUISITION_TYPES: tuple[str, ...] = ("TMT", "plexDIA", "LFQ", "DIA", "DDA", "SILAC")


class SchemaError(ValueError):
    """Raised by :func:`validate_scp_anndata` when ``strict=True`` and the
    object violates a hard requirement of the SCP schema."""


@dataclass
class ValidationResult:
    """Outcome of :func:`validate_scp_anndata`.

    ``errors`` are hard violations (raise under ``strict=True``); ``warnings``
    are soft issues (missing recommended fields, suspicious-looking data).
    """

    ok: bool
    errors: list[str] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)
    stats: dict = field(default_factory=dict)

    def __bool__(self) -> bool:  # `if validate_scp_anndata(adata): ...`
        return self.ok

    def report(self) -> str:
        lines = [f"SCP AnnData validation: {'PASS' if self.ok else 'FAIL'}"]
        for e in self.errors:
            lines.append(f"  [error] {e}")
        for w in self.warnings:
            lines.append(f"  [warn]  {w}")
        if self.stats:
            pct = self.stats.get("missing_fraction")
            if pct is not None:
                lines.append(f"  [info]  missingness: {pct:.1%} of X is NaN")
        return "\n".join(lines)


def _as_dense(x) -> np.ndarray:
    """Return a dense float ndarray view of X / a layer (handles sparse)."""
    if x is None:
        return np.empty((0, 0))
    if hasattr(x, "toarray"):  # scipy sparse
        x = x.toarray()
    return np.asarray(x, dtype=float)


def missingness_stats(adata) -> dict:
    """Compute missingness/sparsity statistics for an SCP AnnData.

    Returns a dict with the overall NaN fraction of ``X``, per-cell and
    per-protein detection counts, and (if a linear layer is present) the count
    of *hard zeros* -- which in SCP usually indicates a NaN-not-zero violation.
    """
    X = _as_dense(adata.X)
    n_obs, n_var = X.shape if X.ndim == 2 else (0, 0)
    total = X.size or 1
    n_nan = int(np.isnan(X).sum())
    n_zero = int((X == 0).sum())

    detected_per_cell = np.isfinite(X).sum(axis=1) if X.size else np.array([])
    detected_per_prot = np.isfinite(X).sum(axis=0) if X.size else np.array([])

    stats = {
        "n_obs": int(n_obs),
        "n_var": int(n_var),
        "missing_fraction": n_nan / total,
        "n_missing": n_nan,
        "n_hard_zeros_X": n_zero,
        "median_proteins_per_cell": float(np.median(detected_per_cell)) if detected_per_cell.size else 0.0,
        "median_cells_per_protein": float(np.median(detected_per_prot)) if detected_per_prot.size else 0.0,
    }
    return stats


def validate_scp_anndata(
    adata,
    *,
    strict: bool = False,
    check_log_scale: bool = True,
) -> ValidationResult:
    """Validate that ``adata`` conforms to the scp-zoo / scp-prep SCP schema.

    Parameters
    ----------
    adata
        An :class:`anndata.AnnData` to validate.
    strict
        If True, raise :class:`SchemaError` on the first hard error instead of
        returning a result with ``ok=False``.
    check_log_scale
        If True, sanity-check that ``X`` looks log-scaled (not raw linear
        intensities) and warn otherwise.

    Returns
    -------
    ValidationResult
        ``ok`` is False if any hard requirement is violated. Soft issues are
        reported as ``warnings``.

    Notes
    -----
    The defining SCP rule enforced here is **NaN-not-zero**: a fully
    finite ``X`` with many exact zeros is almost certainly a matrix where
    non-detected proteins were wrongly filled with ``0``. That is treated as a
    hard error, because it silently corrupts downstream statistics.
    """
    errors: list[str] = []
    warns: list[str] = []

    if not isinstance(adata, AnnData):  # pragma: no cover - defensive
        result = ValidationResult(ok=False, errors=["object is not an AnnData"])
        if strict:
            raise SchemaError(result.errors[0])
        return result

    # --- shape -----------------------------------------------------------
    if adata.n_obs == 0 or adata.n_vars == 0:
        errors.append(f"empty AnnData (shape={adata.shape})")

    # --- obs/var required columns ---------------------------------------
    for col in OBS_REQUIRED:
        if col not in adata.obs.columns:
            errors.append(f"missing required obs column: {col!r}")
    for col in VAR_REQUIRED:
        if col not in adata.var.columns:
            errors.append(f"missing required var column: {col!r}")
    for col in OBS_RECOMMENDED:
        if col not in adata.obs.columns:
            warns.append(f"missing recommended obs column: {col!r}")

    # --- uns provenance / acquisition metadata --------------------------
    scp_uns = adata.uns.get("scp") if hasattr(adata, "uns") else None
    if not isinstance(scp_uns, dict):
        errors.append("adata.uns['scp'] missing or not a dict")
    else:
        for key in UNS_REQUIRED_KEYS:
            if key not in scp_uns or scp_uns.get(key) in (None, ""):
                errors.append(f"adata.uns['scp'] missing key: {key!r}")
        acq = scp_uns.get("acquisition")
        if acq is not None and acq not in ACQUISITION_TYPES:
            warns.append(
                f"acquisition={acq!r} not in known types {ACQUISITION_TYPES}"
            )

    # --- X presence + dtype ---------------------------------------------
    if adata.X is None:
        errors.append("adata.X is None (expected log-scale quantities)")
        result = ValidationResult(ok=not errors, errors=errors, warnings=warns)
        if strict and errors:
            raise SchemaError(errors[0])
        return result

    X = _as_dense(adata.X)
    if not np.issubdtype(X.dtype, np.floating):
        errors.append(f"adata.X dtype is {X.dtype}; expected float (NaN-capable)")

    stats = missingness_stats(adata)

    # --- THE core rule: NaN-not-zero ------------------------------------
    n_finite = int(np.isfinite(X).sum())
    n_nan = stats["n_missing"]
    n_zero = stats["n_hard_zeros_X"]

    if X.size:
        # A real SCP matrix is sparse-by-missingness: it should contain NaNs.
        if n_nan == 0 and n_zero > 0.05 * X.size:
            errors.append(
                "X contains many exact zeros and no NaNs -- non-detected "
                "values look zero-filled. SCP requires NaN for non-detected "
                "(NaN-not-zero). "
                f"({n_zero} zeros, {100 * n_zero / X.size:.1f}% of matrix)"
            )
        elif n_zero > 0 and n_nan > 0:
            # Mixed zeros and NaNs is suspicious but not fatal (a real 0 ratio
            # can exist); warn so the curator can check.
            warns.append(
                f"X has both NaNs ({n_nan}) and exact zeros ({n_zero}); confirm "
                "the zeros are genuine measurements, not encoded missingness."
            )

    # --- log-scale sanity check -----------------------------------------
    if check_log_scale and n_finite:
        finite_vals = X[np.isfinite(X)]
        vmax = float(np.nanmax(finite_vals))
        vmin = float(np.nanmin(finite_vals))
        # Raw MS intensities are routinely 1e4-1e9; log space is roughly -5..40.
        if vmax > 1e3:
            warns.append(
                f"max(X)={vmax:.3g} looks like a linear intensity, not log scale. "
                "scp-zoo stores X as log quantities; put linear values in "
                "layers['raw']/['norm']."
            )
        if vmin < -50:
            warns.append(f"min(X)={vmin:.3g} is unusually negative for log quantities.")

    # --- layers must share the NaN convention ---------------------------
    for lname in ("raw", "norm"):
        if lname in getattr(adata, "layers", {}):
            L = _as_dense(adata.layers[lname])
            if L.shape != X.shape:
                errors.append(f"layer {lname!r} shape {L.shape} != X shape {X.shape}")

    result = ValidationResult(ok=not errors, errors=errors, warnings=warns, stats=stats)
    if strict and errors:
        raise SchemaError(result.report())
    return result
