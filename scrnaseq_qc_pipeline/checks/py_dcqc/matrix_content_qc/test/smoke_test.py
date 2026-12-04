#!/usr/bin/env python3
"""Smoke test for the matrix_content_qc image: runs it on generated
CellRanger matrix archives (CELLRANGER-MATRIX-TAR) the way nf-dcqc does and
checks each exit code and the metrics.

  python3 matrix_content_qc/test/smoke_test.py --image qc-matrix-content-qc:test
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from smoke_test_lib import ERROR, FAIL, PASS, Case, expect, run, write_matrix_tar, write_not_gzip  # noqa: E402

# 3 genes (MT-CO1, GAPDH, ACTB) x 3 barcodes. Barcode UMI totals: 12, 5, 3.
GOOD_COUNTS = {(0, 0): 2, (1, 0): 10, (2, 1): 5, (1, 2): 3}


def good(d: Path):
    write_matrix_tar(d / "s_matrix.tar.gz", GOOD_COUNTS)
    return ["s_matrix.tar.gz"]


def check_good(result):
    m = result.metrics()
    want = {
        "n_barcodes": 3, "n_features": 3, "shape": [3, 3], "nnz": 4,
        "n_nonempty_barcodes": 3, "n_empty_barcodes": 0, "frac_empty": 0.0,
        "median_umi_per_cell": 5.0, "median_genes_per_cell": 1.0,
    }
    wrong = {k: (m.get(k), v) for k, v in want.items() if m.get(k) != v}
    expect(not wrong, f"metrics (got, expected): {wrong}")
    # Only barcode BC0 has MT- counts: 2/12. Median over (2/12, 0, 0) is 0.
    expect(m.get("median_mito_fraction") == 0.0, f"median_mito_fraction {m.get('median_mito_fraction')}")


def all_empty(d: Path):
    write_matrix_tar(d / "s_matrix.tar.gz", {})
    return ["s_matrix.tar.gz"]


def check_all_empty(result):
    m = result.metrics()
    expect(m.get("n_nonempty_barcodes") == 0 and m.get("frac_empty") == 1.0, f"metrics {m}")


def not_an_archive(d: Path):
    write_not_gzip(d / "s_matrix.tar.gz")
    return ["s_matrix.tar.gz"]


def missing(d: Path):
    return ["s_matrix.tar.gz"]


CASES = [
    Case("good_archive", good, PASS, check_good),
    Case("no_counts", all_empty, FAIL, check_all_empty),
    Case("not_an_archive", not_an_archive, FAIL),
    Case("missing_file", missing, ERROR),
]

if __name__ == "__main__":
    run(CASES, __doc__)
