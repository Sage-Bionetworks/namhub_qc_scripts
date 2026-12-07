"""pytest fixtures for the tests in each check's test/ folder.

  pytest scrnaseq_qc_pipeline/checks/py_dcqc/fastqc

builds the fastqc image from its Dockerfile (from the repo root, as the
publishing workflow does) and runs every test against it. To test an image
that's already built instead, pass --image CHECK=IMAGE, e.g.
  pytest scrnaseq_qc_pipeline/checks/py_dcqc/kraken2_qc --image kraken2_qc=qc-kraken2-qc:test
"""
from __future__ import annotations

import shutil
import subprocess
from pathlib import Path

import pytest

from dcqc_testing import Result, run_image

REPO_ROOT = Path(__file__).resolve().parents[3]


def pytest_addoption(parser):
    parser.addoption(
        "--image", action="append", default=[], metavar="CHECK=IMAGE",
        help="Test this already-built image for CHECK (a folder name in checks/py_dcqc, "
             "e.g. fastqc=qc-fastqc:test) instead of building one. Repeatable.",
    )


@pytest.fixture(scope="module")
def check_image(request) -> str:
    """The image for the check whose test/ folder this test module is in."""
    if shutil.which("docker") is None:
        pytest.fail("docker is not installed or not on PATH", pytrace=False)
    check_dir = Path(request.module.__file__).resolve().parents[1]
    check = check_dir.name

    given = {}
    for value in request.config.getoption("--image"):
        name, sep, image = value.partition("=")
        if not sep:
            pytest.fail(f"--image {value!r}: expected CHECK=IMAGE", pytrace=False)
        given[name] = image
    if check in given:
        image = given[check]
        inspect = subprocess.run(["docker", "image", "inspect", image], capture_output=True, text=True)
        if inspect.returncode != 0:
            pytest.fail(f"--image {check}={image}: no such image", pytrace=False)
        return image

    image = f"namhub-qc-{check.replace('_', '-')}:pytest"
    build = subprocess.run(
        ["docker", "build", "-f", str(check_dir / "Dockerfile"), "-t", image, str(REPO_ROOT)],
        capture_output=True, text=True,
    )
    if build.returncode != 0:
        pytest.fail(f"docker build of {check} failed:\n{build.stderr[-3000:]}", pytrace=False)
    return image


@pytest.fixture
def run_check(check_image, tmp_path):
    """Run the check on files already written to tmp_path, by name."""
    def run(*filenames: str) -> Result:
        return run_image(check_image, tmp_path, list(filenames))
    return run
