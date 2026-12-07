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

Each Kraken2 run loads the database (about 8 GB) into memory, one time
for each input file, so each run takes some time and the runner needs more
than 8 GB of RAM. To keep the number of loads small, each test checks as
much as it can in one run: 4 loads in total.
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
    # GIVEN two valid mates, and a species name with a space in it, which
    # must get through the container's shell as one argument
    write_random_fastq(tmp_path / "s_R1.fastq.gz", seed=1)
    write_random_fastq(tmp_path / "s_R2.fastq.gz", seed=2)

    # WHEN the image runs on them
    result = run_image("s_R1.fastq.gz", "s_R2.fastq.gz", "--expected-species", "Homo sapiens")

    # THEN it passes, with each file's classification read from the real
    # Kraken2 report, and the species is reported with no reads
    assert result.exit_code == PASS, result.stderr
    assert result.stderr == ""
    expected_species = {"expected_species": "Homo sapiens", "expected_species_pct": 0.0}
    assert result.metrics == {"files": [
        {**_random_reads_metrics("s_R1.fastq.gz"), **expected_species},
        {**_random_reads_metrics("s_R2.fastq.gz"), **expected_species},
    ]}


def test_bad_gzip_fails(run_image: RunImage, tmp_path: Path) -> None:
    # GIVEN an R1 that is not gzip and an R2 cut off halfway
    write_not_gzip(tmp_path / "s_R1.fastq.gz")
    write_truncated_gzip(tmp_path / "s_R2.fastq.gz", seed=2)

    # WHEN the image runs on them
    result = run_image("s_R1.fastq.gz", "s_R2.fastq.gz")

    # THEN it fails (not an error: gzip started on each file, then could not
    # read it), and each file has its error -- with the messages the unit
    # tests use
    assert result.exit_code == FAIL, result.stderr
    r1_message = "gzip could not read s_R1.fastq.gz: gzip: s_R1.fastq.gz: not in gzip format"
    r2_message = "gzip could not read s_R2.fastq.gz: gzip: s_R2.fastq.gz: unexpected end of file"
    assert result.metrics == {"files": [
        {"fname": "s_R1.fastq.gz", "error": r1_message},
        {"fname": "s_R2.fastq.gz", "error": r2_message},
    ]}
    assert result.stderr.strip() == f"s_R1.fastq.gz: {r1_message}; s_R2.fastq.gz: {r2_message}"


def test_missing_file_is_an_error(run_image: RunImage, tmp_path: Path) -> None:
    # GIVEN no input file, so Kraken2 never starts and the database is not
    # loaded

    # WHEN the image runs on a file that does not exist
    result = run_image("s.fastq.gz")

    # THEN it is an error, with no metrics
    assert result.exit_code == ERROR
    assert result.stdout == ""
    assert result.stderr.strip() == "s.fastq.gz: file not found or not readable"
