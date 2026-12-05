"""Tests for the matrix_content_qc image (input: a CELLRANGER-MATRIX-TAR
archive), run the way nf-dcqc runs it.

  pytest scrnaseq_qc_pipeline/checks/py_dcqc/matrix_content_qc
"""
from dcqc_testing import ERROR, FAIL, PASS, write_matrix_tar, write_not_gzip

# 3 genes (MT-CO1, GAPDH, ACTB) x 3 barcodes. Barcode UMI totals: 12, 5, 3.
GOOD_COUNTS = {(0, 0): 2, (1, 0): 10, (2, 1): 5, (1, 2): 3}


class TestMatrixContentQc:
    def test_good_archive_passes_with_expected_metrics(self, run_check, tmp_path):
        write_matrix_tar(tmp_path / "s_matrix.tar.gz", GOOD_COUNTS)

        result = run_check("s_matrix.tar.gz")

        assert result.exit_code == PASS, result.stderr
        metrics = result.metrics
        assert {k: metrics[k] for k in (
            "n_barcodes", "n_features", "shape", "nnz", "n_nonempty_barcodes", "n_empty_barcodes",
            "frac_empty", "median_umi_per_cell", "median_genes_per_cell",
        )} == {
            "n_barcodes": 3, "n_features": 3, "shape": [3, 3], "nnz": 4,
            "n_nonempty_barcodes": 3, "n_empty_barcodes": 0, "frac_empty": 0.0,
            "median_umi_per_cell": 5.0, "median_genes_per_cell": 1.0,
        }
        # Only BC0 has MT- counts (2 of 12), so the median over (2/12, 0, 0) is 0.
        assert metrics["median_mito_fraction"] == 0.0

    def test_no_counts_fails(self, run_check, tmp_path):
        write_matrix_tar(tmp_path / "s_matrix.tar.gz", {})

        result = run_check("s_matrix.tar.gz")

        assert result.exit_code == FAIL
        assert result.metrics["n_nonempty_barcodes"] == 0
        assert result.metrics["frac_empty"] == 1.0

    def test_not_an_archive_fails(self, run_check, tmp_path):
        write_not_gzip(tmp_path / "s_matrix.tar.gz")

        result = run_check("s_matrix.tar.gz")

        assert result.exit_code == FAIL
        assert "not a usable matrix archive" in result.stderr

    def test_missing_file_is_an_error(self, run_check, tmp_path):
        result = run_check("s_matrix.tar.gz")

        assert result.exit_code == ERROR
        assert "file not found" in result.stderr
