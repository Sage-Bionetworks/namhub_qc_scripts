"""pytest fixtures for the tests in each check's test/ folder.

  pytest scrnaseq_qc_pipeline/checks/py_dcqc/fastqc

runs the fastqc check's tests: they call its run.py main() directly, in a
temporary working directory, the way nf-dcqc invokes it (bare filenames
relative to the working directory). No Docker is needed.
"""
from __future__ import annotations

import sys
from pathlib import Path
from types import ModuleType

import pytest

from dcqc_testing import Result, check_stdout, load_check


def pytest_addoption(parser) -> None:
    """Register --image NAME=IMAGE, which CI gives to the tests in each
    check's docker_test/ folder (see publish-py-dcqc-images.yml)."""
    parser.addoption(
        "--image",
        action="append",
        default=[],
        metavar="NAME=IMAGE",
        help="Docker image to test for the check NAME. Can be repeated.",
    )


def _test_dir(request) -> Path:
    return Path(request.module.__file__).resolve().parent


@pytest.fixture(scope="module")
def check(request) -> ModuleType:
    """The run.py module of the check whose test/ folder this test module
    is in. Tests replace its tool calls with monkeypatch."""
    return load_check(_test_dir(request).parent)


@pytest.fixture
def test_data(request) -> Path:
    """The check's test/data/ folder: tool output recorded from its image."""
    return _test_dir(request) / "data"


@pytest.fixture
def run_check(check, tmp_path, monkeypatch, capsys):
    """Run the check's main() in tmp_path with these command-line
    arguments, and return its exit code, stdout and stderr."""
    monkeypatch.chdir(tmp_path)

    def run(*args: str) -> Result:
        monkeypatch.setattr(sys, "argv", ["run.py", *args])
        capsys.readouterr()
        exit_code = check.main()
        out, err = capsys.readouterr()
        result = Result(exit_code, out, err)
        check_stdout(result)
        return result

    return run
