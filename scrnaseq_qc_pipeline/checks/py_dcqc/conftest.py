"""pytest fixtures for the tests in each check's test/ folder.

  pytest scrnaseq_qc_pipeline/checks/py_dcqc/fastqc

runs the fastqc check's tests: they call its run.py main() directly, in a
temporary working directory, the way nf-dcqc invokes it (bare filenames
relative to the working directory). No Docker is needed.
"""
from __future__ import annotations

import os
import sys
from pathlib import Path
from types import ModuleType

import pytest

from dcqc_testing import Result, check_stdout, load_check


@pytest.fixture(scope="session")
def image() -> str:
    """The Docker image for the tests in a check's docker_test/ folder.
    CI sets DCQC_IMAGE to the image it built (see
    publish-py-dcqc-images.yml). If DCQC_IMAGE is not set, the test skips."""
    name = os.environ.get("DCQC_IMAGE")
    if not name:
        pytest.skip("DCQC_IMAGE is not set")
    return name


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
