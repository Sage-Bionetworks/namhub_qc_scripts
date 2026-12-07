"""Tests for the kraken2_qc Docker image.

CI runs them against the image it built, before it pushes the image:

  DCQC_IMAGE=IMAGE pytest \
    scrnaseq_qc_pipeline/checks/py_dcqc/kraken2_qc/docker_test

Each test writes its FASTQ files, then runs the image on them the way
nf-dcqc does (see run_image in ../../conftest.py), with the real Kraken2 and
the Standard-8 database baked into the image. Without DCQC_IMAGE, the tests
are errors.

The test/ unit tests replace Kraken2 with recorded output, so these tests
are the only ones that find problems in the image itself: a missing kraken2
or gzip binary, or one that can't run as a non-root user, a database that is
missing or not readable by that user, a missing kraken_qc.py or
scrnaseq_common.py, or a Kraken2 version whose report parse_kraken2_report
can't read. They also show when the recorded reports and gzip messages in
test/data/ and the unit tests no longer match the real output.

Each run loads the database (about 8 GB) into memory, so each test takes
some time and the runner needs more than 8 GB of RAM.
"""
from pathlib import Path

from testing_helpers import (
    ERROR,
    FAIL,
    PASS,
    RunImage,
    write_not_gzip,
    write_random_fastq,
    write_truncated_gzip,
)


def _random_reads_metrics(name: str, n_reads: int = 5000) -> dict:
    """Random reads: Kraken2 classifies none of them, as in
    test/data/random_reads.kraken2report.txt."""
    return {"fname": name, "n_reads": n_reads, "classified_pct": 0.0,
            "unclassified_pct": 100.0, "top_species": []}


def test_good_pair_passes(run_image: RunImage, tmp_path: Path) -> None:
    # GIVEN two valid mates
    write_random_fastq(tmp_path / "s_R1.fastq.gz", seed=1)
    write_random_fastq(tmp_path / "s_R2.fastq.gz", seed=2)

    # WHEN the image runs on them
    result = run_image("s_R1.fastq.gz", "s_R2.fastq.gz")

    # THEN it passes, with each file's classification read from the real
    # Kraken2 report
    assert result.exit_code == PASS, result.stderr
    assert result.stderr == ""
    assert result.metrics == {"files": [
        _random_reads_metrics("s_R1.fastq.gz"), _random_reads_metrics("s_R2.fastq.gz"),
    ]}


def test_good_single_file_passes(run_image: RunImage, tmp_path: Path) -> None:
    write_random_fastq(tmp_path / "s.fastq.gz")

    result = run_image("s.fastq.gz")

    assert result.exit_code == PASS, result.stderr
    assert result.metrics == {"files": [_random_reads_metrics("s.fastq.gz")]}


def test_expected_species_is_reported(run_image: RunImage, tmp_path: Path) -> None:
    # GIVEN a species name with a space in it, which must get through the
    # container's shell as one argument
    write_random_fastq(tmp_path / "s.fastq.gz")

    result = run_image("s.fastq.gz", "--expected-species", "Homo sapiens")

    # THEN it passes, and the species is reported with no reads
    assert result.exit_code == PASS, result.stderr
    file_metrics = result.metrics["files"][0]
    assert file_metrics["expected_species"] == "Homo sapiens"
    assert file_metrics["expected_species_pct"] == 0.0


def test_truncated_gzip_fails(run_image: RunImage, tmp_path: Path) -> None:
    # GIVEN a good R1 and an R2 cut off halfway
    write_random_fastq(tmp_path / "s_R1.fastq.gz", seed=1)
    write_truncated_gzip(tmp_path / "s_R2.fastq.gz", seed=2)

    result = run_image("s_R1.fastq.gz", "s_R2.fastq.gz")

    # THEN it fails (not an error: gzip started on R2, then could not read
    # it), and only R2 has an error -- with the message the unit tests use
    assert result.exit_code == FAIL, result.stderr
    files = result.metrics["files"]
    assert files[0] == _random_reads_metrics("s_R1.fastq.gz")
    message = "gzip could not read s_R2.fastq.gz: gzip: s_R2.fastq.gz: unexpected end of file"
    assert files[1] == {"fname": "s_R2.fastq.gz", "error": message}
    assert result.stderr.strip() == f"s_R2.fastq.gz: {message}"


def test_not_gzip_fails(run_image: RunImage, tmp_path: Path) -> None:
    write_not_gzip(tmp_path / "s.fastq.gz")

    result = run_image("s.fastq.gz")

    assert result.exit_code == FAIL, result.stderr
    message = "gzip could not read s.fastq.gz: gzip: s.fastq.gz: not in gzip format"
    assert result.metrics == {"files": [{"fname": "s.fastq.gz", "error": message}]}
    assert result.stderr.strip() == f"s.fastq.gz: {message}"


def test_missing_mate_is_an_error(run_image: RunImage, tmp_path: Path) -> None:
    write_random_fastq(tmp_path / "s_R1.fastq.gz")

    result = run_image("s_R1.fastq.gz", "s_R2.fastq.gz")

    assert result.exit_code == ERROR
    assert result.stdout == ""
    assert result.stderr.strip() == "s_R2.fastq.gz: file not found or not readable"
