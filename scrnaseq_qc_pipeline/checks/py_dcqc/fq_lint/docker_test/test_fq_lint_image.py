"""Tests for the fq_lint Docker image.

CI runs them against the image it built, before it pushes the image:

  DCQC_IMAGE=IMAGE pytest \
    scrnaseq_qc_pipeline/checks/py_dcqc/fq_lint/docker_test

Each test writes its FASTQ files, then runs the image on them the way
nf-dcqc does (see run_image in ../../conftest.py), with the real fq. Without
DCQC_IMAGE, the tests are errors.

The test/ unit tests replace fq with recorded output, so these tests are the
only ones that find problems in the image itself: a missing fq binary, or
one that can't run as a non-root user, a missing qc_common/ or
scrnaseq_common.py, or an fq version whose output parse_fq_lint_output
can't read. They also show when the recorded logs in test/data/ no longer
match the real fq output.
"""
from pathlib import Path

from testing_helpers import (
    ERROR,
    FAIL,
    PASS,
    RunImage,
    write_bad_record_fastq,
    write_not_gzip,
    write_random_fastq,
    write_truncated_gzip,
)


def _good_metrics(name: str, records: int = 5000) -> dict:
    return {"fname": name, "status": "pass", "records": records,
            "n_errors": 0, "n_warnings": 0, "errors": []}


def test_good_pair_passes(run_image: RunImage, tmp_path: Path) -> None:
    # GIVEN two valid mates
    write_random_fastq(tmp_path / "s_R1.fastq.gz", seed=1)
    write_random_fastq(tmp_path / "s_R2.fastq.gz", seed=2)

    # WHEN the image runs on them
    result = run_image("s_R1.fastq.gz", "s_R2.fastq.gz")

    # THEN it passes, with both files' record counts read from fq's output
    assert result.exit_code == PASS, result.stderr
    assert result.stderr == ""
    assert result.metrics == {"files": [
        _good_metrics("s_R1.fastq.gz"), _good_metrics("s_R2.fastq.gz"),
    ]}


def test_good_single_file_passes(run_image: RunImage, tmp_path: Path) -> None:
    write_random_fastq(tmp_path / "s.fastq.gz")

    result = run_image("s.fastq.gz")

    assert result.exit_code == PASS, result.stderr
    assert result.metrics == {"files": [_good_metrics("s.fastq.gz")]}


def test_bad_record_fails(run_image: RunImage, tmp_path: Path) -> None:
    # GIVEN a file with a quality string shorter than its sequence
    write_bad_record_fastq(tmp_path / "s.fastq.gz")

    result = run_image("s.fastq.gz")

    # THEN it fails on fq's S005 validator
    assert result.exit_code == FAIL, result.stderr
    file_metrics = result.metrics["files"][0]
    assert file_metrics["status"] == "fail"
    assert file_metrics["records"] == 2
    assert file_metrics["n_errors"] == 1
    assert "[S005] ConsistentSeqQualValidator" in file_metrics["errors"][0]
    # AND fq's color codes are removed from the error lines
    assert "\x1b[" not in file_metrics["errors"][0]
    assert result.stderr.startswith("s.fastq.gz: ")
    assert "[S005]" in result.stderr


def test_truncated_gzip_fails(run_image: RunImage, tmp_path: Path) -> None:
    # GIVEN a good R1 and an R2 cut off halfway
    write_random_fastq(tmp_path / "s_R1.fastq.gz", seed=1)
    write_truncated_gzip(tmp_path / "s_R2.fastq.gz", seed=2)

    result = run_image("s_R1.fastq.gz", "s_R2.fastq.gz")

    # THEN it fails (not an error: fq started on R2, then could not parse
    # it), and only R2 fails
    assert result.exit_code == FAIL, result.stderr
    files = result.metrics["files"]
    assert files[0] == _good_metrics("s_R1.fastq.gz")
    assert files[1]["fname"] == "s_R2.fastq.gz"
    assert files[1]["status"] == "fail"
    assert "s_R2.fastq.gz: fq lint could not parse the file" in result.stderr
    assert "corrupt deflate stream" in result.stderr


def test_not_gzip_fails(run_image: RunImage, tmp_path: Path) -> None:
    write_not_gzip(tmp_path / "s.fastq.gz")

    result = run_image("s.fastq.gz")

    assert result.exit_code == FAIL, result.stderr
    assert result.metrics["files"][0]["status"] == "fail"
    assert "s.fastq.gz: fq lint could not parse the file" in result.stderr
    assert "invalid gzip header" in result.stderr


def test_missing_mate_is_an_error(run_image: RunImage, tmp_path: Path) -> None:
    write_random_fastq(tmp_path / "s_R1.fastq.gz")

    result = run_image("s_R1.fastq.gz", "s_R2.fastq.gz")

    assert result.exit_code == ERROR
    assert result.stdout == ""
    assert result.stderr.strip() == "s_R2.fastq.gz: file not found or not readable"


def test_mates_with_different_read_counts_pass(
    run_image: RunImage, tmp_path: Path
) -> None:
    # GIVEN mates with different read counts, which fq's paired check
    # (P001) would report
    write_random_fastq(tmp_path / "s_R1.fastq.gz", n_reads=5000, seed=1)
    write_random_fastq(tmp_path / "s_R2.fastq.gz", n_reads=4000, seed=2)

    result = run_image("s_R1.fastq.gz", "s_R2.fastq.gz")

    # THEN it passes: each file is linted on its own, so P001 never runs
    assert result.exit_code == PASS, result.stderr
    assert result.metrics == {"files": [
        _good_metrics("s_R1.fastq.gz", 5000), _good_metrics("s_R2.fastq.gz", 4000),
    ]}
