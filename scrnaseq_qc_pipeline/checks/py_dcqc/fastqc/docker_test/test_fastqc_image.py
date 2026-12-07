"""Tests for the fastqc Docker image.

CI runs them against the image it built, before it pushes the image:

  pytest scrnaseq_qc_pipeline/checks/py_dcqc/fastqc/docker_test --image fastqc=IMAGE

This is a placeholder until the real image tests are written.
"""


def test_placeholder():
    """Placeholder test that always passes."""
    assert True
