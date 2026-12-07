"""pytest fixtures for the tests in each check's test/ folder.

  pytest scrnaseq_qc_pipeline/checks/py_dcqc/fastqc

runs the fastqc check's tests: they call its run.py main() directly, in a
temporary working directory, the way nf-dcqc invokes it (bare filenames
relative to the working directory). No Docker is needed.

The tests in each check's docker_test/ folder use run_image instead: it
runs the image named by the DCQC_IMAGE environment variable. If
DCQC_IMAGE is not set, those tests are errors.
"""
from __future__ import annotations

import os
import sys
from collections.abc import Callable
from pathlib import Path
from types import ModuleType

import pytest

import testing_helpers
from testing_helpers import Result, check_stdout, load_check


def _test_dir(request: pytest.FixtureRequest) -> Path:
    return Path(request.module.__file__).resolve().parent


@pytest.fixture(scope="module")
def check(request: pytest.FixtureRequest) -> ModuleType:
    """The run.py module of the check whose test/ folder this test module
    is in. Tests replace its tool calls with monkeypatch."""
    return load_check(_test_dir(request).parent)


@pytest.fixture
def test_data(request: pytest.FixtureRequest) -> Path:
    """The check's test/data/ folder: tool output recorded from its image."""
    return _test_dir(request) / "data"


@pytest.fixture
def run_check(
    check: ModuleType,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> Callable[..., Result]:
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


@pytest.fixture
def run_image(tmp_path: Path) -> Callable[..., Result]:
    """Run the DCQC_IMAGE image's run.py in tmp_path with these
    command-line arguments and return its exit
    code, stdout and stderr. The test is an error if DCQC_IMAGE is not
    set, and fails if the run takes longer than timeout seconds."""
    image = os.environ.get("DCQC_IMAGE")
    if not image:
        pytest.fail("DCQC_IMAGE is not set: no image to test")

    def run(*args: str, timeout: float = 600) -> Result:
        try:
            result = testing_helpers.run_image(image, tmp_path, list(args), timeout)
        except testing_helpers.ImageTimeout as exc:
            pytest.fail(str(exc))
        check_stdout(result)
        return result

    return run
