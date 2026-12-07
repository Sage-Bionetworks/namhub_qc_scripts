"""Tests for the fastqc Docker image.

CI runs them against the image it built, before it pushes the image:

  DCQC_IMAGE=IMAGE pytest \
    scrnaseq_qc_pipeline/checks/py_dcqc/fastqc/docker_test

Each test writes its FASTQ files, then runs the image on them the way
nf-dcqc does (see run_image in ../../conftest.py), with the real FastQC and
MultiQC. Without DCQC_IMAGE, the tests are skipped.

The test/ unit tests replace FastQC and MultiQC with recorded output, so
these tests are the only ones that find problems in the image itself: a
missing tool or file, a MultiQC version whose output read_multiqc_data
can't read, or FastQC hanging with no font (the timeout makes that a
failure).
"""
from collections.abc import Callable
from pathlib import Path

from testing_helpers import (
    ERROR,
    FAIL,
    PASS,
    Result,
    write_identical_fastq,
    write_not_gzip,
    write_random_fastq,
    write_truncated_gzip,
)

# The run_image fixture: run(*args, timeout=600) -> Result.
RunImage = Callable[..., Result]

CANNOT_PROCESS = "FastQC could not process the file: "


def test_good_pair_passes_with_all_metrics(
    run_image: RunImage, tmp_path: Path
) -> None:
    # GIVEN two valid mates
    write_random_fastq(tmp_path / "s_R1.fastq.gz", seed=1)
    write_random_fastq(tmp_path / "s_R2.fastq.gz", seed=2)

    # WHEN the image runs on them
    result = run_image("s_R1.fastq.gz", "s_R2.fastq.gz")

    # THEN it passes
    assert result.exit_code == PASS, result.stderr
    assert result.stderr == ""
    metrics = result.metrics

    # AND every FastQC module is reported for each file, none FAIL
    files = metrics["files"]
    assert [f["fname"] for f in files] == ["s_R1.fastq.gz", "s_R2.fastq.gz"]
    for f in files:
        assert f["total_sequences"] == 5000
        assert f["sequence_length"] == 75
        assert len(f["modules"]) == 10, f["modules"]
        assert "FAIL" not in f["modules"].values(), f["modules"]

    # AND the R1/R2 read counts are compared
    assert metrics["aggregate"]["paired_fastq_parity"] == (
        "Per-mate read counts: s_R1.fastq.gz=5000, s_R2.fastq.gz=5000"
    )

    # AND MultiQC 1.14 ran, and read_multiqc_data could read its report
    multiqc = metrics["multiqc"]
    assert "error" not in multiqc, multiqc.get("error")
    tables = multiqc["tables"]
    assert set(tables["multiqc_fastqc"]) == {"s_R1", "s_R2"}
    general_stats = tables["multiqc_general_stats"]["s_R1"]
    assert general_stats["fastqc.total_sequences"] == 5000
    assert multiqc["plots"]
    assert multiqc["html_data"]["fastqc_seq_content"], (
        "per-base sequence content (HTML-only) missing"
    )
    section_ids = [s["id"] for s in multiqc["sections"]]
    assert "fastqc_per_base_sequence_quality" in section_ids


def test_good_single_file_passes(run_image: RunImage, tmp_path: Path) -> None:
    write_random_fastq(tmp_path / "s.fastq.gz")

    result = run_image("s.fastq.gz")

    assert result.exit_code == PASS, result.stderr
    assert [f["fname"] for f in result.metrics["files"]] == ["s.fastq.gz"]
    multiqc = result.metrics["multiqc"]
    assert "error" not in multiqc, multiqc.get("error")


def test_identical_reads_fail(run_image: RunImage, tmp_path: Path) -> None:
    # GIVEN a file where every read is the same, at low quality
    write_identical_fastq(tmp_path / "s.fastq.gz")

    result = run_image("s.fastq.gz")

    # THEN it fails on FastQC's FAIL modules, with metrics still written
    assert result.exit_code == FAIL, result.stderr
    modules = result.metrics["files"][0]["modules"]
    assert modules["Sequence Duplication Levels"] == "FAIL"
    assert result.stderr.strip() == (
        "s.fastq.gz: FastQC FAIL module(s): Per base sequence quality, "
        "Per sequence quality scores, Per base sequence content, "
        "Sequence Duplication Levels, Overrepresented sequences"
    )


def test_truncated_gzip_fails(run_image: RunImage, tmp_path: Path) -> None:
    # GIVEN a good R1 and an R2 cut off halfway
    write_random_fastq(tmp_path / "s_R1.fastq.gz", seed=1)
    write_truncated_gzip(tmp_path / "s_R2.fastq.gz", seed=2)

    # WHEN the image runs on them (FastQC must stop, not hang)
    result = run_image("s_R1.fastq.gz", "s_R2.fastq.gz")

    # THEN only R2 has an error
    assert result.exit_code == FAIL, result.stderr
    files = result.metrics["files"]
    assert "error" not in files[0]
    message = (
        CANNOT_PROCESS
        + "uk.ac.babraham.FastQC.Sequence.SequenceFormatException: "
        "Ran out of data in the middle of a fastq entry.  "
        "Your file is probably truncated"
    )
    assert files[1] == {"fname": "s_R2.fastq.gz", "error": message}
    assert result.stderr.strip() == f"s_R2.fastq.gz: {message}"


def test_not_gzip_fails(run_image: RunImage, tmp_path: Path) -> None:
    write_not_gzip(tmp_path / "s.fastq.gz")

    result = run_image("s.fastq.gz")

    assert result.exit_code == FAIL, result.stderr
    assert result.metrics["files"][0]["error"] == (
        CANNOT_PROCESS + "java.util.zip.ZipException: Not in GZIP format"
    )


def test_missing_mate_is_an_error(
    run_image: RunImage, tmp_path: Path
) -> None:
    write_random_fastq(tmp_path / "s_R1.fastq.gz")

    result = run_image("s_R1.fastq.gz", "s_R2.fastq.gz")

    assert result.exit_code == ERROR
    assert result.stdout == ""
    assert result.stderr.strip() == (
        "s_R2.fastq.gz: file not found or not readable"
    )
