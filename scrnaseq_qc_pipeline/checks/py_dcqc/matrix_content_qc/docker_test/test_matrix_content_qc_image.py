"""Tests for the matrix_content_qc Docker image.

CI runs them against the image it built, before it pushes the image:

  DCQC_IMAGE=IMAGE pytest \
    scrnaseq_qc_pipeline/checks/py_dcqc/matrix_content_qc/docker_test

Each test writes a small CellRanger matrix, then runs the image on it the
way nf-dcqc does (see run_image in ../../conftest.py), with the numpy and
scipy versions pinned in the image. Without DCQC_IMAGE, the tests are
errors.

The test/ unit tests run run.py in the test environment, so these tests
are the only ones that find problems in the image itself: a missing numpy
or scipy, a missing matrix_qc.py or scrnaseq_common.py, a check that can't
run as a non-root user with no home directory, or a numpy/scipy version
whose behavior changes the metrics. A scipy sparse API change in the
mitochondrial fraction does not change the exit code (run.py records it as
mito_fraction_error), so the tests make sure that key is not there.
"""
import gzip
import tarfile
from pathlib import Path

from testing_helpers import (
    ERROR,
    FAIL,
    PASS,
    RunImage,
    write_matrix_tar,
    write_not_gzip,
)

# 3 genes (MT-CO1, GAPDH, ACTB) x 3 barcodes. Barcode UMI totals: 12, 5, 3.
GOOD_COUNTS = {(0, 0): 2, (1, 0): 10, (2, 1): 5, (1, 2): 3}

GOOD_METRICS = {
    "n_barcodes": 3, "n_features": 3, "shape": [3, 3], "nnz": 4,
    "n_nonempty_barcodes": 3, "n_empty_barcodes": 0, "frac_empty": 0.0,
    "median_umi_per_cell": 5.0, "median_genes_per_cell": 1.0,
    # Only BC0 has MT- counts (2 of 12), so the median over (2/12, 0, 0) is 0.
    "median_mito_fraction": 0.0,
}

MATRIX_FILES = ("barcodes.tsv.gz", "features.tsv.gz", "matrix.mtx.gz")


def _extract(archive: Path, dest: Path) -> None:
    with tarfile.open(archive) as tar:
        tar.extractall(dest, filter="data")


def test_good_archive_passes(run_image: RunImage, tmp_path: Path) -> None:
    # GIVEN a good matrix archive
    write_matrix_tar(tmp_path / "s_matrix.tar.gz", GOOD_COUNTS)

    # WHEN the image runs on it
    result = run_image("s_matrix.tar.gz")

    # THEN it passes, with all metrics computed by the image's numpy and
    # scipy, and no mito_fraction_error
    assert result.exit_code == PASS, result.stderr
    assert result.stderr == ""
    assert result.metrics == GOOD_METRICS


def test_three_files_pass(run_image: RunImage, tmp_path: Path) -> None:
    # GIVEN the archive's three files, extracted
    write_matrix_tar(tmp_path / "s_matrix.tar.gz", GOOD_COUNTS)
    _extract(tmp_path / "s_matrix.tar.gz", tmp_path)

    result = run_image(*MATRIX_FILES)

    # THEN the metrics are the same as for the archive
    assert result.exit_code == PASS, result.stderr
    assert result.stderr == ""
    assert result.metrics == GOOD_METRICS


def test_uncompressed_tar_with_top_level_folder_passes(
    run_image: RunImage, tmp_path: Path
) -> None:
    # GIVEN an uncompressed .tar with the files (not gzipped) in a
    # top-level folder, and genes.tsv (CellRanger v2) for the features
    write_matrix_tar(tmp_path / "orig.tar.gz", GOOD_COUNTS)
    src = tmp_path / "src"
    _extract(tmp_path / "orig.tar.gz", src)
    folder = src / "filtered_feature_bc_matrix"
    folder.mkdir()
    for name, plain in (
        ("barcodes.tsv.gz", "barcodes.tsv"),
        ("features.tsv.gz", "genes.tsv"),
        ("matrix.mtx.gz", "matrix.mtx"),
    ):
        data = gzip.decompress((src / name).read_bytes())
        (folder / plain).write_bytes(data)
    with tarfile.open(tmp_path / "s_matrix.tar", "w") as tar:
        tar.add(folder, arcname="filtered_feature_bc_matrix")

    result = run_image("s_matrix.tar")

    assert result.exit_code == PASS, result.stderr
    assert result.metrics == GOOD_METRICS


def test_no_counts_fails(run_image: RunImage, tmp_path: Path) -> None:
    # GIVEN a matrix with no counts at all
    write_matrix_tar(tmp_path / "s_matrix.tar.gz", {})

    result = run_image("s_matrix.tar.gz")

    # THEN it fails, with the metrics still written
    assert result.exit_code == FAIL, result.stderr
    assert result.metrics["n_nonempty_barcodes"] == 0
    assert result.metrics["n_empty_barcodes"] == 3
    assert result.metrics["frac_empty"] == 1.0
    assert result.metrics["median_umi_per_cell"] == 0.0
    assert "mito_fraction_error" not in result.metrics
    assert result.stderr.strip() == (
        "s_matrix.tar.gz: no barcode has any counts (3 barcodes, nnz=0)"
    )


def test_unparseable_matrix_fails(run_image: RunImage, tmp_path: Path) -> None:
    # GIVEN good barcodes and features, but a matrix that is not MatrixMarket
    write_matrix_tar(tmp_path / "s_matrix.tar.gz", GOOD_COUNTS)
    _extract(tmp_path / "s_matrix.tar.gz", tmp_path)
    bad_matrix = gzip.compress(b"not a MatrixMarket file\n")
    (tmp_path / "matrix.mtx.gz").write_bytes(bad_matrix)

    result = run_image(*MATRIX_FILES)

    # THEN the image's scipy raises, and the check fails with an empty
    # metrics object so stdout stays valid JSON
    assert result.exit_code == FAIL, result.stderr
    assert result.metrics == {}
    assert result.stderr.startswith(
        "matrix.mtx.gz: Could not parse matrix.mtx.gz"
    )


def test_not_an_archive_fails(run_image: RunImage, tmp_path: Path) -> None:
    write_not_gzip(tmp_path / "s_matrix.tar.gz")

    result = run_image("s_matrix.tar.gz")

    assert result.exit_code == FAIL, result.stderr
    assert result.stdout == ""
    assert result.stderr.startswith(
        "s_matrix.tar.gz: not a usable matrix archive"
    )


def test_missing_file_is_an_error(run_image: RunImage) -> None:
    result = run_image("s_matrix.tar.gz")

    assert result.exit_code == ERROR
    assert result.stdout == ""
    assert result.stderr.strip() == "s_matrix.tar.gz: file not found"


def test_cellranger_output_class_is_recorded(
    run_image: RunImage, tmp_path: Path
) -> None:
    write_matrix_tar(tmp_path / "s_matrix.tar.gz", GOOD_COUNTS)

    result = run_image(
        "s_matrix.tar.gz", "--cellranger-output-class", "filtered"
    )

    assert result.exit_code == PASS, result.stderr
    assert result.metrics == {
        **GOOD_METRICS, "cellranger_output_class": "filtered"
    }


def test_larger_matrix_passes_quickly(
    run_image: RunImage, tmp_path: Path
) -> None:
    # GIVEN 2000 genes (the first 13 are MT-) x 1000 barcodes, with about 40
    # counts in each barcode
    n_genes, n_barcodes = 2000, 1000
    genes = tuple(f"MT-G{i}" if i < 13 else f"GENE{i}" for i in range(n_genes))
    counts = {(g, b): 1 + (g + b) % 5
              for b in range(n_barcodes) for g in range(b % 7, n_genes, 50)}
    write_matrix_tar(
        tmp_path / "s_matrix.tar.gz", counts,
        n_barcodes=n_barcodes, genes=genes,
    )

    # WHEN the image runs on it, with a short timeout
    result = run_image("s_matrix.tar.gz", timeout=60)

    # THEN it passes, and computes the mitochondrial fraction
    assert result.exit_code == PASS, result.stderr
    metrics = result.metrics
    assert metrics["n_barcodes"] == n_barcodes
    assert metrics["n_features"] == n_genes
    assert metrics["shape"] == [n_genes, n_barcodes]
    assert metrics["nnz"] == len(counts)
    assert metrics["n_nonempty_barcodes"] == n_barcodes
    assert metrics["median_genes_per_cell"] == 40.0
    assert "mito_fraction_error" not in metrics
    assert 0.0 <= metrics["median_mito_fraction"] < 1.0
