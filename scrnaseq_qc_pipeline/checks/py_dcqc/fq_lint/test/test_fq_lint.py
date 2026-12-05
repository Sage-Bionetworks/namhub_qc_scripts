"""Tests for the fq_lint image, run the way nf-dcqc runs it.

  pytest scrnaseq_qc_pipeline/checks/py_dcqc/fq_lint
"""
import gzip

from dcqc_testing import ERROR, FAIL, PASS, write_fastq_gz, write_not_gzip, write_truncated_gz


class TestFqLint:
    def test_good_pair_passes(self, run_check, tmp_path):
        # GIVEN two valid mates
        write_fastq_gz(tmp_path / "s_R1.fastq.gz", seed=1, mate=1)
        write_fastq_gz(tmp_path / "s_R2.fastq.gz", seed=2, mate=2)

        # WHEN the check runs on them
        result = run_check("s_R1.fastq.gz", "s_R2.fastq.gz")

        # THEN it passes, with both files linted in full
        assert result.exit_code == PASS, result.stderr
        files = result.metrics["files"]
        assert [f["status"] for f in files] == ["pass", "pass"]
        assert [f["records"] for f in files] == [500, 500]

    def test_good_single_file_passes(self, run_check, tmp_path):
        write_fastq_gz(tmp_path / "s.fastq.gz")

        result = run_check("s.fastq.gz")

        assert result.exit_code == PASS, result.stderr

    def test_bad_record_fails(self, run_check, tmp_path):
        # GIVEN a file whose second record's quality is shorter than its sequence
        with gzip.open(tmp_path / "s.fastq.gz", "wt") as fh:
            fh.write("@read0\nACGTACGT\n+\nIIIIIIII\n@read1\nACGTACGT\n+\nIIII\n")

        result = run_check("s.fastq.gz")

        assert result.exit_code == FAIL
        file_metrics = result.metrics["files"][0]
        assert file_metrics["status"] == "fail"
        assert file_metrics["n_errors"] > 0

    def test_truncated_gzip_fails(self, run_check, tmp_path):
        # GIVEN a good R1 and an R2 whose gzip stream is cut off
        write_fastq_gz(tmp_path / "s_R1.fastq.gz", n_reads=5000, mate=1)
        write_fastq_gz(tmp_path / "full_R2.fastq.gz", n_reads=5000, seed=2, mate=2)
        write_truncated_gz(tmp_path / "full_R2.fastq.gz", tmp_path / "s_R2.fastq.gz")

        result = run_check("s_R1.fastq.gz", "s_R2.fastq.gz")

        # THEN only R2 fails
        assert result.exit_code == FAIL
        assert [f["status"] for f in result.metrics["files"]] == ["pass", "fail"]

    def test_not_gzip_fails(self, run_check, tmp_path):
        write_not_gzip(tmp_path / "s.fastq.gz")

        result = run_check("s.fastq.gz")

        assert result.exit_code == FAIL

    def test_missing_mate_is_an_error(self, run_check, tmp_path):
        write_fastq_gz(tmp_path / "s_R1.fastq.gz", mate=1)

        result = run_check("s_R1.fastq.gz", "s_R2.fastq.gz")

        assert result.exit_code == ERROR
        assert "s_R2.fastq.gz" in result.stderr
