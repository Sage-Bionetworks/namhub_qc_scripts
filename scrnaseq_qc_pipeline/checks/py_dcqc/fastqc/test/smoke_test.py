#!/usr/bin/env python3
"""Smoke test for the fastqc image: runs it on generated FASTQ files the way
nf-dcqc does and checks each exit code and the metrics (FastQC per file, the
R1/R2 comparison, and the MultiQC report).

  python3 fastqc/test/smoke_test.py --image qc-fastqc:test
"""
import gzip
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from smoke_test_lib import (  # noqa: E402
    ERROR, FAIL, PASS, Case, expect, run, write_fastq_gz, write_not_gzip, write_truncated_gz,
)


def good_pair(d: Path):
    write_fastq_gz(d / "s_R1.fastq.gz", n_reads=5000, seed=1, mate=1)
    write_fastq_gz(d / "s_R2.fastq.gz", n_reads=5000, seed=2, mate=2)
    return ["s_R1.fastq.gz", "s_R2.fastq.gz"]


def check_good_pair(result):
    m = result.metrics()
    files = m["files"]
    expect([f["total_sequences"] for f in files] == [5000, 5000],
           f"total_sequences {[f.get('total_sequences') for f in files]}")
    for f in files:
        expect(f["modules"] and "FAIL" not in f["modules"].values(), f"{f['fname']} modules {f['modules']}")
    expect("paired_fastq_parity" in m["aggregate"], f"aggregate {m['aggregate']}")
    multiqc = m["multiqc"]
    expect("error" not in multiqc, f"MultiQC failed: {multiqc.get('error')}")
    for key in ("version", "tables", "general_stats_headers", "plots", "html_data", "sections"):
        expect(key in multiqc, f"multiqc metrics have no {key!r}")
    expect(multiqc["html_data"].get("fastqc_seq_content"),
           "per-base sequence content (data only the HTML report holds) missing")
    expect(len(multiqc["sections"]) > 0, "no MultiQC report sections")


def identical_reads(d: Path):
    # Every read the same: FastQC fails the duplication and overrepresented
    # sequence modules.
    seq = "ACGTTGCAAGCTTCGAGCTAGGCTAACGTTGCAAGCTTCGAGCTAGGCTAACGTTGCAAGCTTCGAGCTAGGCTA"
    with gzip.open(d / "s.fastq.gz", "wt") as fh:
        for i in range(500):
            fh.write(f"@read{i}\n{seq}\n+\n{'I' * len(seq)}\n")
    return ["s.fastq.gz"]


def check_identical_reads(result):
    m = result.metrics()
    modules = m["files"][0]["modules"]
    expect("FAIL" in modules.values(), f"no module FAIL: {modules}")
    expect(m["files"][0]["n_overrepresented_sequences"] >= 1, "no overrepresented sequence reported")


def good_and_truncated(d: Path):
    write_fastq_gz(d / "s_R1.fastq.gz", n_reads=5000, mate=1)
    write_fastq_gz(d / "full_R2.fastq.gz", n_reads=5000, seed=2, mate=2)
    write_truncated_gz(d / "full_R2.fastq.gz", d / "s_R2.fastq.gz")
    return ["s_R1.fastq.gz", "s_R2.fastq.gz"]


def check_good_and_truncated(result):
    files = result.metrics()["files"]
    expect("error" not in files[0] and "error" in files[1], f"per-file errors {[f.get('error') for f in files]}")


def not_gzip(d: Path):
    write_not_gzip(d / "s.fastq.gz")
    return ["s.fastq.gz"]


def good_and_missing(d: Path):
    write_fastq_gz(d / "s_R1.fastq.gz", mate=1)
    return ["s_R1.fastq.gz", "s_R2.fastq.gz"]


CASES = [
    Case("good_pair", good_pair, PASS, check_good_pair),
    Case("identical_reads", identical_reads, FAIL, check_identical_reads),
    Case("good_and_truncated_gzip", good_and_truncated, FAIL, check_good_and_truncated),
    Case("not_gzip", not_gzip, FAIL),
    Case("good_and_missing_file", good_and_missing, ERROR),
]

if __name__ == "__main__":
    run(CASES, __doc__)
