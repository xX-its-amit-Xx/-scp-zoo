"""Generic loaders that turn published SCP tables into standardized AnnData.

Three input shapes cover almost every published single-cell proteomics dataset:

1. **Processed matrix** (proteins x cells, or cells x proteins) as CSV/TSV --
   :func:`load_processed_matrix`. This is what the Slavov-lab "Proteins-
   processed.csv" / "Proteins_SC.txt" files look like.
2. **Long format** from a search engine (MaxQuant ``evidence.txt`` /
   DIA-NN ``report.tsv``) -- :func:`load_long_format`. One row per
   peptide/precursor-in-a-run; we pivot to a protein x cell matrix.
3. **scpdata CSV export** -- :func:`load_scpdata_csv`. The R ``scpdata`` package
   (Vanderaa & Gatto) exposes QFeatures objects; exporting an assay's
   ``assay()`` + ``colData()`` to CSV yields a matrix + metadata pair that we
   ingest here. See ``README`` for the R snippet.

Every loader returns an :class:`anndata.AnnData` obeying the scp-zoo schema
(see :mod:`scp_zoo.schema`): ``X`` = log quantities, ``NaN`` = non-detected,
linear values in ``layers['raw']``, acquisition/provenance in ``uns['scp']``.
"""

from __future__ import annotations

import os
import shutil
import subprocess
import tempfile
from pathlib import Path
from typing import Iterable, Mapping, Sequence

import numpy as np
import pandas as pd
from anndata import AnnData

__all__ = [
    "load_processed_matrix",
    "load_long_format",
    "load_scpdata_csv",
    "load_scpdata_rda",
    "build_anndata",
]

#: Bundled R helper that extracts a QFeatures assay + colData to CSV.
_EXTRACT_R = Path(__file__).with_name("_extract_qfeatures.R")


# --- shared assembly -------------------------------------------------------

def _safe_log2(linear: np.ndarray) -> np.ndarray:
    """log2 of a linear matrix, mapping non-positive/zero -> NaN (non-detected).

    SCP quantities are ratios or intensities that are strictly positive when
    detected; 0 / negative / NaN all mean "not detected", which we encode as
    NaN per the NaN-not-zero rule.
    """
    out = np.array(linear, dtype=float, copy=True)
    with np.errstate(invalid="ignore"):
        out[~np.isfinite(out)] = np.nan
        out[out <= 0] = np.nan
        out = np.log2(out)
    return out


def build_anndata(
    matrix: pd.DataFrame,
    *,
    obs: pd.DataFrame | None = None,
    var: pd.DataFrame | None = None,
    acquisition: str,
    uns: Mapping | None = None,
    already_log: bool = False,
    store_raw: bool = True,
) -> AnnData:
    """Assemble a schema-conformant AnnData from a cells x proteins matrix.

    Parameters
    ----------
    matrix
        DataFrame indexed by cell/sample id (rows) with proteins as columns.
        Values are *linear* quantities unless ``already_log`` is True. Missing
        values must already be NaN.
    obs, var
        Optional per-cell / per-protein metadata, aligned (by index) to the
        matrix rows / columns. Missing entries are filled.
    acquisition
        One of :data:`scp_zoo.schema.ACQUISITION_TYPES` (e.g. ``"TMT"``).
    uns
        Extra metadata merged into ``adata.uns['scp']`` (citation, doi, ...).
    already_log
        If True, ``matrix`` is treated as log-scale and copied to ``X`` as-is;
        otherwise ``X = log2(matrix)`` and the linear values go to
        ``layers['raw']``.
    store_raw
        If True (and not ``already_log``), keep the linear matrix in
        ``layers['raw']``.
    """
    matrix = matrix.apply(pd.to_numeric, errors="coerce")
    linear = matrix.to_numpy(dtype=float)

    if already_log:
        X = np.array(linear, dtype=float, copy=True)
        X[~np.isfinite(X)] = np.nan
    else:
        X = _safe_log2(linear)

    obs_df = _align_meta(obs, matrix.index, axis="obs")
    var_df = _align_meta(var, matrix.columns, axis="var")

    adata = AnnData(X=X, obs=obs_df, var=var_df)
    adata.obs_names = matrix.index.astype(str)
    adata.var_names = matrix.columns.astype(str)

    if store_raw and not already_log:
        raw = np.array(linear, dtype=float, copy=True)
        raw[~np.isfinite(raw)] = np.nan
        adata.layers["raw"] = raw

    scp_uns: dict = {"acquisition": acquisition}
    if uns:
        scp_uns.update(dict(uns))
    adata.uns["scp"] = scp_uns
    return adata


def _align_meta(meta: pd.DataFrame | None, index, axis: str) -> pd.DataFrame:
    idx = pd.Index([str(i) for i in index])
    if meta is None:
        df = pd.DataFrame(index=idx)
    else:
        meta = meta.copy()
        meta.index = meta.index.astype(str)
        df = meta.reindex(idx)
    # Guarantee the schema's required key columns exist.
    if axis == "obs" and "sample_id" not in df.columns:
        df["sample_id"] = idx
    if axis == "var" and "protein_id" not in df.columns:
        df["protein_id"] = idx
    return df


# --- 1. processed matrix ---------------------------------------------------

def load_processed_matrix(
    path: str | os.PathLike[str],
    *,
    acquisition: str,
    orientation: str = "auto",
    sep: str | None = None,
    id_col: str | int | None = 0,
    metadata: str | os.PathLike[str] | pd.DataFrame | None = None,
    metadata_id_col: str | int | None = 0,
    metadata_sep: str | None = None,
    already_log: bool = False,
    uns: Mapping | None = None,
    drop_columns: Sequence[str] | None = None,
) -> AnnData:
    """Load a processed protein x cell (or cell x protein) matrix into AnnData.

    Parameters
    ----------
    path
        CSV/TSV file. The first column (``id_col``) holds protein ids when the
        file is proteins x cells (the common SCP layout), or cell ids when it is
        cells x proteins.
    acquisition
        Acquisition type for ``uns['scp']`` (e.g. ``"plexDIA"``).
    orientation
        ``"proteins_x_cells"``, ``"cells_x_proteins"``, or ``"auto"`` (default:
        infer by assuming more proteins than single cells, then transpose so the
        result is always cells x proteins).
    sep
        Delimiter; inferred from extension (``.tsv``/``.txt`` -> tab, else
        comma) when ``None``.
    id_col
        Column to use as the row index of the *raw* table.
    metadata
        Optional per-cell metadata: a path to a CSV/TSV, or a ready DataFrame.
        Rows are matched to cells by ``metadata_id_col``.
    already_log
        If True, values are treated as log-scale and not re-logged.
    drop_columns
        Names of non-quantitative columns to drop before building the matrix
        (e.g. annotation columns mixed into a protein table).
    """
    sep = _infer_sep(path, sep)
    raw = pd.read_csv(path, sep=sep, low_memory=False)

    raw = _set_index(raw, id_col)
    if drop_columns:
        raw = raw.drop(columns=[c for c in drop_columns if c in raw.columns])

    # Keep only numeric value columns for the quantitative matrix.
    quant = raw.apply(pd.to_numeric, errors="coerce")
    # Drop columns that are entirely non-numeric (text annotation columns).
    quant = quant.loc[:, quant.notna().any(axis=0)]

    matrix = _orient(quant, orientation)

    obs = None
    if metadata is not None:
        obs = _load_metadata(metadata, metadata_id_col, metadata_sep)

    return build_anndata(
        matrix,
        obs=obs,
        acquisition=acquisition,
        uns=uns,
        already_log=already_log,
    )


def _orient(quant: pd.DataFrame, orientation: str) -> pd.DataFrame:
    """Return a cells x proteins matrix from a numeric table."""
    if orientation == "cells_x_proteins":
        return quant
    if orientation == "proteins_x_cells":
        return quant.T
    if orientation == "auto":
        # Heuristic: SCP files are usually proteins (many rows) x cells (fewer
        # columns). If rows > cols, assume proteins x cells and transpose.
        return quant.T if quant.shape[0] >= quant.shape[1] else quant
    raise ValueError(f"unknown orientation: {orientation!r}")


# --- 2. long format (MaxQuant / DIA-NN) ------------------------------------

def load_long_format(
    path: str | os.PathLike[str],
    *,
    acquisition: str,
    sep: str | None = None,
    protein_col: str | None = None,
    sample_col: str | None = None,
    value_col: str | None = None,
    aggfunc: str = "median",
    metadata: str | os.PathLike[str] | pd.DataFrame | None = None,
    metadata_id_col: str | int | None = 0,
    metadata_sep: str | None = None,
    already_log: bool = False,
    uns: Mapping | None = None,
) -> AnnData:
    """Pivot a long-format search-engine table into a cell x protein AnnData.

    Works on MaxQuant ``evidence.txt`` and DIA-NN ``report.tsv``. Column names
    are auto-detected from common conventions but can be overridden.

    Parameters
    ----------
    protein_col
        Protein/gene id column. Auto: ``Protein.Group``, ``Protein.Ids``,
        ``Leading razor protein``, ``Proteins``, ``protein``.
    sample_col
        Run/cell id column. Auto: ``Run``, ``File.Name``, ``Raw file``.
    value_col
        Quantity column. Auto: ``PG.MaxLFQ``, ``Precursor.Normalised``,
        ``Intensity``, ``Reporter intensity corrected``.
    aggfunc
        Aggregation when multiple rows map to the same (protein, sample)
        (``"median"``, ``"sum"``, ``"mean"``, ``"max"``).
    """
    sep = _infer_sep(path, sep)
    df = pd.read_csv(path, sep=sep, low_memory=False)

    protein_col = protein_col or _first_present(
        df, ["Protein.Group", "Protein.Ids", "Leading razor protein", "Proteins", "protein", "PG.ProteinGroups"]
    )
    sample_col = sample_col or _first_present(
        df, ["Run", "File.Name", "Raw file", "sample", "Sample"]
    )
    value_col = value_col or _first_present(
        df,
        ["PG.MaxLFQ", "Precursor.Normalised", "Precursor.Quantity", "Intensity", "intensity", "Reporter intensity corrected 1"],
    )
    if not (protein_col and sample_col and value_col):
        raise ValueError(
            "Could not auto-detect long-format columns; got "
            f"protein={protein_col!r}, sample={sample_col!r}, value={value_col!r}. "
            "Pass protein_col/sample_col/value_col explicitly."
        )

    df = df[[protein_col, sample_col, value_col]].copy()
    df[value_col] = pd.to_numeric(df[value_col], errors="coerce")
    df = df.dropna(subset=[value_col])

    # Pivot to samples (rows=cells) x proteins (cols). Missing -> NaN naturally.
    matrix = df.pivot_table(
        index=sample_col,
        columns=protein_col,
        values=value_col,
        aggfunc=aggfunc,
    )

    obs = None
    if metadata is not None:
        obs = _load_metadata(metadata, metadata_id_col, metadata_sep)

    uns = dict(uns or {})
    uns.setdefault("long_format_columns", {
        "protein": protein_col, "sample": sample_col, "value": value_col, "aggfunc": aggfunc,
    })
    return build_anndata(
        matrix,
        obs=obs,
        acquisition=acquisition,
        uns=uns,
        already_log=already_log,
    )


# --- 3. scpdata CSV export -------------------------------------------------

def load_scpdata_csv(
    assay_csv: str | os.PathLike[str],
    coldata_csv: str | os.PathLike[str] | None = None,
    *,
    acquisition: str,
    sep: str | None = None,
    already_log: bool = True,
    uns: Mapping | None = None,
) -> AnnData:
    """Load a CSV export of an R ``scpdata`` / ``QFeatures`` assay into AnnData.

    The R side (see README) writes ``assay(qf[["proteins"]])`` -- a proteins x
    cells matrix with rownames=proteins, colnames=cells -- and, optionally,
    ``colData(qf)`` -- a cells x metadata table. scpdata protein assays are
    already log-normalized, so ``already_log`` defaults to True.
    """
    sep = _infer_sep(assay_csv, sep)
    mat = pd.read_csv(assay_csv, sep=sep, index_col=0, low_memory=False)
    matrix = mat.T  # proteins x cells -> cells x proteins

    obs = None
    if coldata_csv is not None:
        obs = _load_metadata(coldata_csv, 0, sep)

    return build_anndata(
        matrix,
        obs=obs,
        acquisition=acquisition,
        uns=uns,
        already_log=already_log,
    )


# --- 4. scpdata .Rda (QFeatures) via R -------------------------------------

def _find_rscript(explicit: str | None = None) -> str | None:
    """Locate an Rscript executable (explicit arg > env > PATH)."""
    for cand in (explicit, os.environ.get("SCP_ZOO_RSCRIPT"), "Rscript", "Rscript.exe"):
        if not cand:
            continue
        found = shutil.which(cand) if os.path.basename(cand) == cand else (cand if os.path.exists(cand) else None)
        if found:
            return found
    return None


def load_scpdata_rda(
    rda_path: str | os.PathLike[str],
    *,
    acquisition: str,
    assay: str,
    with_coldata: bool = True,
    already_log: bool = True,
    obs_rename: Mapping[str, str] | None = None,
    uns: Mapping | None = None,
    rscript: str | None = None,
) -> AnnData:
    """Load one assay from an scpdata ``QFeatures`` ``.Rda`` into AnnData.

    The Bioconductor ``scpdata`` package distributes curated SCP datasets as
    S4 ``QFeatures`` objects (``.Rda``), mirrored on the ExperimentHub OSN store.
    Reading S4 objects is not supported by pure-Python ``.Rda`` readers, so this
    loader shells out to **R** (an ``Rscript`` on PATH, or ``SCP_ZOO_RSCRIPT``)
    using a bundled helper that extracts the chosen assay + ``colData`` to CSV
    *without* needing the Bioconductor stack installed (base R + S4Vectors only).

    Parameters
    ----------
    rda_path
        Path to the downloaded ``.Rda`` file.
    assay
        Assay name inside the QFeatures object (e.g. ``"proteins_processed"``).
    obs_rename
        Optional ``{source_col: schema_col}`` map to align dataset-specific
        metadata onto the SCP schema (e.g. ``{"SampleType": "cell_type"}``).
    rscript
        Explicit path to an Rscript executable (overrides discovery).

    Raises
    ------
    RuntimeError
        If no R interpreter is available. The error message points to the
        documented CSV-export bridge in the README as a fallback.
    """
    rbin = _find_rscript(rscript)
    if rbin is None:
        raise RuntimeError(
            "Loading scpdata .Rda assays requires R (an 'Rscript' on PATH or the "
            "SCP_ZOO_RSCRIPT environment variable). Install R, or use the CSV-export "
            "bridge: in R, write.csv(assay(qf[['" + assay + "']])) and "
            "write.csv(as.data.frame(colData(qf))), then call load_scpdata_csv(). "
            "See the README ('Bridge from R scpdata')."
        )

    with tempfile.TemporaryDirectory(prefix="scpzoo_rda_") as tmp:
        mat_csv = os.path.join(tmp, "matrix.csv")
        col_csv = os.path.join(tmp, "coldata.csv") if with_coldata else ""
        cmd = [rbin, str(_EXTRACT_R), str(rda_path), assay, mat_csv]
        if with_coldata:
            cmd.append(col_csv)
        proc = subprocess.run(cmd, capture_output=True, text=True)
        if proc.returncode != 0 or not os.path.exists(mat_csv):
            raise RuntimeError(
                f"R extraction failed for assay {assay!r}:\n{proc.stderr.strip() or proc.stdout.strip()}"
            )

        adata = load_scpdata_csv(
            mat_csv,
            col_csv if (with_coldata and os.path.exists(col_csv)) else None,
            acquisition=acquisition,
            already_log=already_log,
            uns=uns,
        )

    if obs_rename:
        for src, dst in obs_rename.items():
            if src in adata.obs.columns and dst not in adata.obs.columns:
                adata.obs[dst] = adata.obs[src]
    return adata


# --- helpers ---------------------------------------------------------------

def _infer_sep(path, sep):
    if sep is not None:
        return sep
    s = str(path).lower()
    if s.endswith((".tsv", ".txt", ".tab")):
        return "\t"
    return ","


def _set_index(df: pd.DataFrame, id_col) -> pd.DataFrame:
    if id_col is None:
        return df
    if isinstance(id_col, int):
        col = df.columns[id_col]
    else:
        col = id_col
    return df.set_index(col)


def _first_present(df: pd.DataFrame, candidates: Iterable[str]) -> str | None:
    cols = set(df.columns)
    for c in candidates:
        if c in cols:
            return c
    return None


def _load_metadata(metadata, id_col, sep) -> pd.DataFrame:
    if isinstance(metadata, pd.DataFrame):
        meta = metadata.copy()
        if id_col is not None and not isinstance(id_col, int) and id_col in meta.columns:
            meta = meta.set_index(id_col)
        return meta
    sep = _infer_sep(metadata, sep)
    meta = pd.read_csv(metadata, sep=sep, low_memory=False)
    return _set_index(meta, id_col)
