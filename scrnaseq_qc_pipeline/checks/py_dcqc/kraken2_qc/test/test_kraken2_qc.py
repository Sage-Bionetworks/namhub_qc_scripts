"""Tests for the kraken2_qc image, run the way nf-dcqc runs it.

Kraken2 loads its ~8 GB database into memory, so the machine (or Docker
Desktop's VM) needs about 10 GB free; with less, Kraken2 is killed and the
passing tests get exit 2.

  pytest scrnaseq_qc_pipeline/checks/py_dcqc/kraken2_qc
"""
import pytest

from dcqc_testing import ERROR, FAIL, PASS, write_fastq_gz, write_not_gzip, write_truncated_gz


class TestKraken2Qc:
    def test_good_pair_passes(self, run_check, tmp_path):
        # GIVEN two valid mates of random reads (Kraken2 only reports, so
        # unclassified reads still pass)
        write_fastq_gz(tmp_path / "s_R1.fastq.gz", seed=1, mate=1)
        write_fastq_gz(tmp_path / "s_R2.fastq.gz", seed=2, mate=2)

        result = run_check("s_R1.fastq.gz", "s_R2.fastq.gz")

        # THEN it passes, with every read counted in each file's report
        assert result.exit_code == PASS, result.stderr
        files = result.metrics["files"]
        assert [f["fname"] for f in files] == ["s_R1.fastq.gz", "s_R2.fastq.gz"]
        for f in files:
            assert f["n_reads"] == 500
            assert f["classified_pct"] + f["unclassified_pct"] == pytest.approx(100, abs=0.1)
            assert isinstance(f["top_species"], list)

    def test_truncated_gzip_fails(self, run_check, tmp_path):
        write_fastq_gz(tmp_path / "s_R1.fastq.gz", n_reads=5000, mate=1)
        write_fastq_gz(tmp_path / "full_R2.fastq.gz", n_reads=5000, seed=2, mate=2)
        write_truncated_gz(tmp_path / "full_R2.fastq.gz", tmp_path / "s_R2.fastq.gz")

        result = run_check("s_R1.fastq.gz", "s_R2.fastq.gz")

        # THEN R1 is classified and R2 has an error (Kraken2 alone would
        # classify R2's reads up to the break and pass)
        assert result.exit_code == FAIL
        files = result.metrics["files"]
        assert files[0]["n_reads"] == 5000
        assert "error" in files[1]

    def test_not_gzip_fails(self, run_check, tmp_path):
        write_not_gzip(tmp_path / "s.fastq.gz")

        result = run_check("s.fastq.gz")

        assert result.exit_code == FAIL

    def test_missing_mate_is_an_error(self, run_check, tmp_path):
        write_fastq_gz(tmp_path / "s_R1.fastq.gz", mate=1)

        result = run_check("s_R1.fastq.gz", "s_R2.fastq.gz")

        assert result.exit_code == ERROR
        assert "s_R2.fastq.gz" in result.stderr
