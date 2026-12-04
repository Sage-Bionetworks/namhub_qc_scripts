"""Tests for the fastqc image (FastQC per file, the R1/R2 comparison and the
MultiQC report), run the way nf-dcqc runs it.

  pytest scrnaseq_qc_pipeline/checks/py_dcqc/fastqc
"""
import gzip

from dcqc_testing import ERROR, FAIL, PASS, write_fastq_gz, write_not_gzip, write_truncated_gz


class TestFastqc:
    def test_good_pair_passes_with_all_metrics(self, run_check, tmp_path):
        # GIVEN two valid mates, large enough that no single read counts as
        # overrepresented
        write_fastq_gz(tmp_path / "s_R1.fastq.gz", n_reads=5000, seed=1, mate=1)
        write_fastq_gz(tmp_path / "s_R2.fastq.gz", n_reads=5000, seed=2, mate=2)

        # WHEN the check runs on them
        result = run_check("s_R1.fastq.gz", "s_R2.fastq.gz")

        # THEN it passes
        assert result.exit_code == PASS, result.stderr
        metrics = result.metrics

        # AND every FastQC module is reported for each file, none FAIL
        files = metrics["files"]
        assert [f["total_sequences"] for f in files] == [5000, 5000]
        for f in files:
            assert len(f["modules"]) == 10, f["modules"]
            assert "FAIL" not in f["modules"].values(), f["modules"]

        # AND the R1/R2 read counts are compared
        assert "paired_fastq_parity" in metrics["aggregate"]

        # AND the MultiQC report's contents are in the metrics
        multiqc = metrics["multiqc"]
        assert "error" not in multiqc, multiqc.get("error")
        for key in ("version", "tables", "general_stats_headers", "plots", "html_data", "sections"):
            assert key in multiqc
        assert multiqc["html_data"].get("fastqc_seq_content"), "per-base sequence content (HTML-only) missing"
        assert multiqc["sections"]

    def test_failed_module_fails(self, run_check, tmp_path):
        # GIVEN a file where every read is the same, so FastQC fails the
        # duplication and overrepresented-sequence modules
        seq = "ACGTTGCAAGCTTCGAGCTAGGCTAACGTTGCAAGCTTCGAGCTAGGCTAACGTTGCAAGCTTCGAGCTAGGCTA"
        with gzip.open(tmp_path / "s.fastq.gz", "wt") as fh:
            for i in range(500):
                fh.write(f"@read{i}\n{seq}\n+\n{'I' * len(seq)}\n")

        result = run_check("s.fastq.gz")

        assert result.exit_code == FAIL
        file_metrics = result.metrics["files"][0]
        assert "FAIL" in file_metrics["modules"].values()
        assert file_metrics["n_overrepresented_sequences"] >= 1
        assert "FAIL module" in result.stderr

    def test_truncated_gzip_fails(self, run_check, tmp_path):
        write_fastq_gz(tmp_path / "s_R1.fastq.gz", n_reads=5000, mate=1)
        write_fastq_gz(tmp_path / "full_R2.fastq.gz", n_reads=5000, seed=2, mate=2)
        write_truncated_gz(tmp_path / "full_R2.fastq.gz", tmp_path / "s_R2.fastq.gz")

        result = run_check("s_R1.fastq.gz", "s_R2.fastq.gz")

        # THEN only R2 has an error
        assert result.exit_code == FAIL
        files = result.metrics["files"]
        assert "error" not in files[0]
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
