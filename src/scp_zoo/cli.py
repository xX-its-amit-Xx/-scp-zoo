"""``scp-zoo`` command-line interface.

Commands
--------
``scp-zoo list``                    list registered datasets
``scp-zoo info <name>``             show one dataset's provenance/citation
``scp-zoo get <name> -o out.h5ad``  download + convert + write an .h5ad
``scp-zoo resources``               print the resolved resource limits
``scp-zoo validate <file.h5ad>``    validate an existing .h5ad against the schema
"""

from __future__ import annotations

from pathlib import Path

import typer

from . import __version__
from ._resource import check_resources

app = typer.Typer(
    add_completion=False,
    no_args_is_help=True,
    help="scp-zoo: load published single-cell proteomics datasets as AnnData.",
)


def _version_callback(value: bool) -> None:
    if value:
        typer.echo(f"scp-zoo {__version__}")
        raise typer.Exit()


@app.callback()
def _main(
    version: bool = typer.Option(
        False, "--version", callback=_version_callback, is_eager=True,
        help="Show version and exit.",
    ),
) -> None:
    """scp-zoo command-line interface."""


@app.command("list")
def list_cmd(
    long: bool = typer.Option(False, "--long", "-l", help="Show full table with DOI/size."),
) -> None:
    """List registered datasets."""
    from .datasets import datasets_table, get_registry

    reg = get_registry()
    if not reg:
        typer.echo("No datasets registered.")
        raise typer.Exit()

    if long:
        df = datasets_table()
        typer.echo(df.to_string(index=False))
    else:
        width = max(len(n) for n in reg)
        for name in sorted(reg):
            ds = reg[name]
            typer.echo(f"{name:<{width}}  [{ds.acquisition}]  {ds.title}")


@app.command("info")
def info_cmd(name: str = typer.Argument(..., help="Dataset name (see `scp-zoo list`).")) -> None:
    """Show provenance, citation, license, and files for a dataset."""
    from .datasets import info as _info

    try:
        ds = _info(name)
    except KeyError as exc:
        typer.secho(str(exc), fg=typer.colors.RED, err=True)
        raise typer.Exit(code=1)

    typer.secho(f"{ds.name}", bold=True)
    typer.echo(f"  title       : {ds.title}")
    typer.echo(f"  acquisition : {ds.acquisition}")
    typer.echo(f"  description : {ds.description}")
    typer.echo(f"  citation    : {ds.citation}")
    typer.echo(f"  doi         : https://doi.org/{ds.doi}" if ds.doi else "  doi         : (n/a)")
    typer.echo(f"  license     : {ds.license}")
    typer.echo(f"  homepage    : {ds.homepage}")
    typer.echo(f"  approx size : {ds.approx_size_mb} MB")
    typer.echo(f"  files       :")
    for role, spec in ds.files.items():
        typer.echo(f"    - {role}: {spec.get('fname', '?')}  ({spec.get('url')})")
    if ds.notes:
        typer.echo(f"  notes       : {ds.notes}")


@app.command("get")
def get_cmd(
    name: str = typer.Argument(..., help="Dataset name (see `scp-zoo list`)."),
    out: Path = typer.Option(..., "--out", "-o", help="Output .h5ad path."),
    no_validate: bool = typer.Option(False, "--no-validate", help="Skip schema validation."),
    force: bool = typer.Option(False, "--force", help="Re-download even if cached."),
) -> None:
    """Download a dataset, convert to AnnData, and write it to an .h5ad file."""
    from .datasets import load

    typer.echo(f"Loading {name!r} ...")
    try:
        adata = load(name, validate=not no_validate, force_download=force)
    except Exception as exc:  # surface download/parse failures cleanly
        typer.secho(f"Failed to load {name!r}: {exc}", fg=typer.colors.RED, err=True)
        raise typer.Exit(code=1)

    out.parent.mkdir(parents=True, exist_ok=True)
    adata.write_h5ad(out)
    val = adata.uns.get("scp", {}).get("validation", {})
    status = "valid" if val.get("ok", None) else ("UNVALIDATED" if not val else "INVALID")
    typer.secho(
        f"Wrote {out}  ({adata.n_obs} cells x {adata.n_vars} proteins, schema: {status})",
        fg=typer.colors.GREEN,
    )
    if val.get("warnings"):
        for w in val["warnings"]:
            typer.echo(f"  [warn] {w}")


@app.command("resources")
def resources_cmd() -> None:
    """Print the resource limits scp-zoo will honour on this machine."""
    status = check_resources(cache_dir=None, verbose=False)
    typer.echo(status.summary())


@app.command("validate")
def validate_cmd(
    path: Path = typer.Argument(..., help="Path to an .h5ad file to validate."),
    strict: bool = typer.Option(False, "--strict", help="Exit non-zero on any error."),
) -> None:
    """Validate an existing .h5ad file against the SCP schema."""
    import anndata as ad

    from .schema import validate_scp_anndata

    adata = ad.read_h5ad(path)
    result = validate_scp_anndata(adata)
    typer.echo(result.report())
    if strict and not result.ok:
        raise typer.Exit(code=1)


if __name__ == "__main__":  # pragma: no cover
    app()
