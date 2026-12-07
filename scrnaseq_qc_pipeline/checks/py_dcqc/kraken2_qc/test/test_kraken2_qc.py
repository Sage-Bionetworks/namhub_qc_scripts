"""Tests for kraken2_qc's run.py.

Kraken2 is replaced with its output recorded from the image (Kraken2 2.1.3,
Standard-8 database), in test/data/:
  human_reads.kraken2report.txt   2000 reads of a human scRNA-seq run
                                  (SRR32923577): 34.05% Homo sapiens
  random_reads.kraken2report.txt  5000 random reads: all unclassified
The CorruptGzipError messages are the ones it raised there for a gzip
stream cut off halfway and for a .gz file that isn't gzip.

  pytest scrnaseq_qc_pipeline/checks/py_dcqc/kraken2_qc
"""
import shutil
import subprocess

import pytest

from testing_helpers import ERROR, FAIL, PASS, touch

GOOD_PAIR = {"s_R1.fastq.gz": "human_reads.kraken2report.txt", "s_R2.fastq.gz": "random_reads.kraken2report.txt"}


@pytest.fixture
def fake_kraken2(check, monkeypatch, test_data):
    """Replace Kraken2 with fake_kraken2({filename: result}), where result
    is a recorded report name, or an exception to raise. Returns the
    list of files Kraken2 was run on."""
    calls = []

    def install(results):
        def run_kraken2(fastq_path, db_path, outdir, threads=4):
            calls.append(fastq_path.name)
            result = results[fastq_path.name]
            if isinstance(result, Exception):
                raise result
            outdir.mkdir(parents=True, exist_ok=True)
            report = outdir / f"{fastq_path.name.removesuffix('.fastq.gz')}.kraken2report.txt"
            shutil.copy(test_data / result, report)
            return report

        monkeypatch.setattr(check, "kraken2_available", lambda: True)
        monkeypatch.setattr(check, "kraken2_db_staged", lambda db_path: True)
        monkeypatch.setattr(check, "run_kraken2", run_kraken2)
        return calls

    return install


def kraken2_failed(returncode: int, stderr: str) -> subprocess.CalledProcessError:
    """The error run_kraken2 raises when Kraken2 exits nonzero."""
    return subprocess.CalledProcessError(returncode, ["kraken2"], "", stderr)


class TestKraken2Qc:
    def test_good_pair_passes(self, run_check, fake_kraken2, tmp_path):
        # GIVEN two readable mates
        touch(*(tmp_path / name for name in GOOD_PAIR))
        fake_kraken2(GOOD_PAIR)

        result = run_check("s_R1.fastq.gz", "s_R2.fastq.gz")

        # THEN it passes, with each file's classification
        assert result.exit_code == PASS, result.stderr
        assert result.stderr == ""
        assert result.metrics == {"files": [
            {"fname": "s_R1.fastq.gz", "n_reads": 2000, "classified_pct": 34.05, "unclassified_pct": 65.95,
             "top_species": [{"name": "Homo sapiens", "pct": 34.05}]},
            # Unclassified reads still pass: Kraken2 only reports.
            {"fname": "s_R2.fastq.gz", "n_reads": 5000, "classified_pct": 0.0, "unclassified_pct": 100.0,
             "top_species": []},
        ]}

    def test_expected_species_is_reported(self, run_check, fake_kraken2, tmp_path):
        touch(tmp_path / "s.fastq.gz")
        fake_kraken2({"s.fastq.gz": "human_reads.kraken2report.txt"})

        result = run_check("s.fastq.gz", "--expected-species", "homo sapiens")

        file_metrics = result.metrics["files"][0]
        assert file_metrics["expected_species"] == "homo sapiens"
        assert file_metrics["expected_species_pct"] == 34.05

    def test_absent_expected_species_still_passes(self, run_check, fake_kraken2, tmp_path):
        touch(tmp_path / "s.fastq.gz")
        fake_kraken2({"s.fastq.gz": "human_reads.kraken2report.txt"})

        result = run_check("s.fastq.gz", "--expected-species", "Mus musculus")

        assert result.exit_code == PASS
        assert result.metrics["files"][0]["expected_species_pct"] == 0.0

    def test_truncated_gzip_fails(self, run_check, check, fake_kraken2, tmp_path):
        touch(tmp_path / "s_R1.fastq.gz", tmp_path / "s_R2.fastq.gz")
        message = "gzip could not read s_R2.fastq.gz: gzip: s_R2.fastq.gz: unexpected end of file"
        fake_kraken2({"s_R1.fastq.gz": "human_reads.kraken2report.txt",
                      "s_R2.fastq.gz": check.CorruptGzipError(message)})

        result = run_check("s_R1.fastq.gz", "s_R2.fastq.gz")

        # THEN R1 is classified and R2 has an error
        assert result.exit_code == FAIL
        files = result.metrics["files"]
        assert files[0]["n_reads"] == 2000
        assert files[1] == {"fname": "s_R2.fastq.gz", "error": message}
        assert result.stderr.strip() == f"s_R2.fastq.gz: {message}"

    def test_not_gzip_fails(self, run_check, check, fake_kraken2, tmp_path):
        touch(tmp_path / "s.fastq.gz")
        fake_kraken2({"s.fastq.gz": check.CorruptGzipError(
            "gzip could not read s.fastq.gz: gzip: s.fastq.gz: not in gzip format"
        )})

        result = run_check("s.fastq.gz")

        assert result.exit_code == FAIL
        assert "not in gzip format" in result.stderr

    def test_kraken2_rejecting_a_file_fails(self, run_check, fake_kraken2, tmp_path):
        touch(tmp_path / "s.fastq")
        fake_kraken2({"s.fastq": kraken2_failed(1, "kraken2: error parsing sequence file")})

        result = run_check("s.fastq")

        assert result.exit_code == FAIL
        assert result.metrics["files"][0]["error"] == (
            "Kraken2 could not process the file (exit 1): kraken2: error parsing sequence file"
        )

    def test_kraken2_out_of_memory_is_an_error(self, run_check, fake_kraken2, tmp_path):
        touch(tmp_path / "s.fastq.gz")
        fake_kraken2({"s.fastq.gz": kraken2_failed(
            1, "terminate called after throwing an instance of 'std::bad_alloc'"
        )})

        result = run_check("s.fastq.gz")

        assert result.exit_code == ERROR
        assert result.stdout == ""
        assert "s.fastq.gz: Kraken2 ran out of memory" in result.stderr

    def test_kraken2_stopped_by_a_signal_is_an_error(self, run_check, fake_kraken2, tmp_path):
        touch(tmp_path / "s.fastq.gz")
        fake_kraken2({"s.fastq.gz": kraken2_failed(-9, "")})

        result = run_check("s.fastq.gz")

        assert result.exit_code == ERROR
        assert result.stderr.strip() == "s.fastq.gz: Kraken2 was stopped by signal 9"

    def test_missing_mate_is_an_error(self, run_check, fake_kraken2, tmp_path):
        touch(tmp_path / "s_R1.fastq.gz")
        calls = fake_kraken2({"s_R1.fastq.gz": "human_reads.kraken2report.txt"})

        result = run_check("s_R1.fastq.gz", "s_R2.fastq.gz")

        assert calls == ["s_R1.fastq.gz"]
        assert result.exit_code == ERROR
        assert result.stderr.strip() == "s_R2.fastq.gz: file not found or not readable"

    def test_error_keeps_the_other_mates_fail_reason(self, run_check, check, fake_kraken2, tmp_path):
        touch(tmp_path / "s_R1.fastq.gz")
        fake_kraken2({"s_R1.fastq.gz": check.CorruptGzipError("gzip could not read s_R1.fastq.gz")})

        result = run_check("s_R1.fastq.gz", "s_R2.fastq.gz")

        assert result.exit_code == ERROR
        assert result.stderr.strip() == (
            "s_R2.fastq.gz: file not found or not readable; s_R1.fastq.gz: gzip could not read s_R1.fastq.gz"
        )

    def test_missing_database_is_an_error(self, run_check, check, fake_kraken2, monkeypatch, tmp_path):
        touch(tmp_path / "s.fastq.gz")
        fake_kraken2({})
        monkeypatch.setattr(check, "kraken2_db_staged", lambda db_path: False)

        result = run_check("s.fastq.gz")

        assert result.exit_code == ERROR
        assert result.stderr.startswith("No Kraken2 database found at /opt/kraken2-db")

    def test_kraken2_not_installed_is_an_error(self, run_check, check, monkeypatch, tmp_path):
        touch(tmp_path / "s.fastq.gz")
        monkeypatch.setattr(check, "kraken2_available", lambda: False)

        result = run_check("s.fastq.gz")

        assert result.exit_code == ERROR
        assert result.stderr.strip() == check.KRAKEN2_INSTALL_HINT

    def test_more_than_two_files_is_an_error(self, run_check, fake_kraken2):
        fake_kraken2({})

        result = run_check("a.fastq.gz", "b.fastq.gz", "c.fastq.gz")

        assert result.exit_code == ERROR
        assert "Expected 1 or 2 fastq files" in result.stderr
