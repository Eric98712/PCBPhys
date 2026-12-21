"""Keep the source distribution, imported package and CLI version in sync."""

import tomllib
from pathlib import Path

import pytest

from pcbphys import __version__
from pcbphys.cli import main


def test_project_package_and_cli_version(capsys):
    with (Path(__file__).resolve().parents[1] / "pyproject.toml").open("rb") as project:
        version = tomllib.load(project)["project"]["version"]
    assert __version__ == version
    with pytest.raises(SystemExit) as result:
        main(["--version"])
    assert result.value.code == 0
    assert capsys.readouterr().out.strip() == version
