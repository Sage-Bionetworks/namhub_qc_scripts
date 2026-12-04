#!/usr/bin/env python3
"""Smoke test for the kraken2_qc image: runs it on generated FASTQ files the
way nf-dcqc does and checks each exit code and the metrics.

Kraken2 loads its ~8 GB database into memory, so the machine (or Docker
Desktop's VM) needs about 10 GB free; with less, Kraken2 is killed and the
good-file cases report exit 2.

  python3 kraken2_qc/test/smoke_test.py --image qc-kraken2-qc:test
"""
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
    expect([f["fname"] for f in files] == ["s_R1.fastq.gz", "s_R2.fastq.gz"], f"files {files}")
    for f in files:
        expect(f["n_reads"] == 500, f"{f['fname']}: n_reads {f.get('n_reads')}, expected 500")
        total = f["classified_pct"] + f["unclassified_pct"]
        expect(abs(total - 100) < 0.1, f"{f['fname']}: classified + unclassified = {total}%")
        expect(isinstance(f["top_species"], list), f"{f['fname']}: top_species {f.get('top_species')}")


def good_and_truncated(d: Path):
    write_fastq_gz(d / "s_R1.fastq.gz", n_reads=5000, mate=1)
    write_fastq_gz(d / "full_R2.fastq.gz", n_reads=5000, seed=2, mate=2)
    write_truncated_gz(d / "full_R2.fastq.gz", d / "s_R2.fastq.gz")
    return ["s_R1.fastq.gz", "s_R2.fastq.gz"]


def check_good_and_truncated(result):
    files = result.metrics()["files"]
    expect(files[0].get("n_reads") == 5000 and "error" in files[1],
           f"expected R1 classified and R2 an error: {files}")


def not_gzip(d: Path):
    write_not_gzip(d / "s.fastq.gz")
    return ["s.fastq.gz"]


def good_and_missing(d: Path):
    write_fastq_gz(d / "s_R1.fastq.gz", mate=1)
    return ["s_R1.fastq.gz", "s_R2.fastq.gz"]


CASES = [
    Case("good_pair", good_pair, PASS, check_good_pair),
    Case("good_and_truncated_gzip", good_and_truncated, FAIL, check_good_and_truncated),
    Case("not_gzip", not_gzip, FAIL),
    Case("good_and_missing_file", good_and_missing, ERROR),
]

if __name__ == "__main__":
    run(CASES, __doc__)
