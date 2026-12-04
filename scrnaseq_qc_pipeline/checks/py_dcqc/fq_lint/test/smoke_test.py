#!/usr/bin/env python3
"""Smoke test for the fq_lint image: runs it on generated FASTQ files the way
nf-dcqc does and checks each exit code.

  python3 fq_lint/test/smoke_test.py --image qc-fq-lint:test
"""
import gzip
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from smoke_test_lib import (  # noqa: E402
    ERROR, FAIL, PASS, Case, expect, run, write_fastq_gz, write_not_gzip, write_truncated_gz,
)


def good_pair(d: Path):
    write_fastq_gz(d / "s_R1.fastq.gz", seed=1, mate=1)
    write_fastq_gz(d / "s_R2.fastq.gz", seed=2, mate=2)
    return ["s_R1.fastq.gz", "s_R2.fastq.gz"]


def check_good_pair(result):
    files = result.metrics()["files"]
    expect([f["status"] for f in files] == ["pass", "pass"], f"per-file status {[f['status'] for f in files]}")
    expect([f["records"] for f in files] == [500, 500], f"records {[f['records'] for f in files]}")


def good_single(d: Path):
    write_fastq_gz(d / "s.fastq.gz")
    return ["s.fastq.gz"]


def bad_record(d: Path):
    # The second record's quality string is shorter than its sequence.
    with gzip.open(d / "s.fastq.gz", "wt") as fh:
        fh.write("@read0\nACGTACGT\n+\nIIIIIIII\n@read1\nACGTACGT\n+\nIIII\n")
    return ["s.fastq.gz"]


def check_bad_record(result):
    files = result.metrics()["files"]
    expect(files[0]["status"] == "fail" and files[0]["n_errors"] > 0, f"metrics {files[0]}")


def good_and_truncated(d: Path):
    write_fastq_gz(d / "s_R1.fastq.gz", n_reads=5000, mate=1)
    write_fastq_gz(d / "full_R2.fastq.gz", n_reads=5000, seed=2, mate=2)
    write_truncated_gz(d / "full_R2.fastq.gz", d / "s_R2.fastq.gz")
    return ["s_R1.fastq.gz", "s_R2.fastq.gz"]


def check_good_and_truncated(result):
    statuses = [f["status"] for f in result.metrics()["files"]]
    expect(statuses == ["pass", "fail"], f"per-file status {statuses}")


def not_gzip(d: Path):
    write_not_gzip(d / "s.fastq.gz")
    return ["s.fastq.gz"]


def good_and_missing(d: Path):
    write_fastq_gz(d / "s_R1.fastq.gz", mate=1)
    return ["s_R1.fastq.gz", "s_R2.fastq.gz"]


CASES = [
    Case("good_pair", good_pair, PASS, check_good_pair),
    Case("good_single", good_single, PASS),
    Case("bad_record", bad_record, FAIL, check_bad_record),
    Case("good_and_truncated_gzip", good_and_truncated, FAIL, check_good_and_truncated),
    Case("not_gzip", not_gzip, FAIL),
    Case("good_and_missing_file", good_and_missing, ERROR),
]

if __name__ == "__main__":
    run(CASES, __doc__)
