from typer.testing import CliRunner

from scp_zoo.cli import app

runner = CliRunner()


def test_list():
    result = runner.invoke(app, ["list"])
    assert result.exit_code == 0
    assert "derks2022_plexdia" in result.stdout


def test_list_long():
    result = runner.invoke(app, ["list", "--long"])
    assert result.exit_code == 0
    assert "acquisition" in result.stdout


def test_info():
    result = runner.invoke(app, ["info", "derks2022_plexdia"])
    assert result.exit_code == 0
    assert "10.1038/s41587-022-01389-w" in result.stdout


def test_info_unknown():
    result = runner.invoke(app, ["info", "nope"])
    assert result.exit_code == 1


def test_version():
    result = runner.invoke(app, ["--version"])
    assert result.exit_code == 0
    assert "scp-zoo" in result.stdout


def test_resources():
    result = runner.invoke(app, ["resources"])
    assert result.exit_code == 0
    assert "threads=" in result.stdout
