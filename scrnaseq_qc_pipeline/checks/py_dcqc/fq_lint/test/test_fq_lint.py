"""Tests for fq_lint's run.py.

`fq lint` is replaced with its output recorded from the image (fq 0.12.0),
in test/data/:
  good.log            a valid file (5000 records), exit 0
  bad_record.log      a record whose quality is shorter than its sequence, exit 1
  truncated_gzip.log  a gzip stream cut off halfway, exit 1
  not_gzip.log        a .gz file that isn't gzip, exit 1

  pytest scrnaseq_qc_pipeline/checks/py_dcqc/fq_lint
"""
from pathlib import Path

import pytest

from testing_helpers import ERROR, FAIL, PASS, touch


@pytest.fixture
def log(test_data):
    """A recorded `fq lint` output, by file name."""
    return lambda name: (test_data / name).read_text()


@pytest.fixture
def fake_fq(check, monkeypatch):
    """Replace `fq lint` with fake_fq({filename: (output, fq's exit
    code)}). Returns the list of files fq was run on."""
    calls = []

    def install(outputs):
        def run_fq_lint(fastqs):
            name = Path(fastqs[0]).name
            calls.append(name)
            return outputs[name]

        monkeypatch.setattr(check, "fq_available", lambda: True)
        monkeypatch.setattr(check, "run_fq_lint", run_fq_lint)
        return calls

    return install


class TestFqLint:
    def test_good_pair_passes(self, run_check, fake_fq, log, tmp_path):
        # GIVEN two valid mates
        touch(tmp_path / "s_R1.fastq.gz", tmp_path / "s_R2.fastq.gz")
        calls = fake_fq({"s_R1.fastq.gz": (log("good.log"), 0), "s_R2.fastq.gz": (log("good.log"), 0)})

        # WHEN the check runs on them
        result = run_check("s_R1.fastq.gz", "s_R2.fastq.gz")

        # THEN each file is linted on its own, and it passes with both
        # files' record counts
        assert calls == ["s_R1.fastq.gz", "s_R2.fastq.gz"]
        assert result.exit_code == PASS, result.stderr
        assert result.metrics == {"files": [
            {"fname": name, "status": "pass", "records": 5000, "n_errors": 0, "n_warnings": 0, "errors": []}
            for name in ("s_R1.fastq.gz", "s_R2.fastq.gz")
        ]}
        assert result.stderr == ""

    def test_good_single_file_passes(self, run_check, fake_fq, log, tmp_path):
        touch(tmp_path / "s.fastq.gz")
        fake_fq({"s.fastq.gz": (log("good.log"), 0)})

        result = run_check("s.fastq.gz")

        assert result.exit_code == PASS, result.stderr
        assert [f["status"] for f in result.metrics["files"]] == ["pass"]

    def test_bad_record_fails(self, run_check, fake_fq, log, tmp_path):
        touch(tmp_path / "s.fastq.gz")
        fake_fq({"s.fastq.gz": (log("bad_record.log"), 1)})

        result = run_check("s.fastq.gz")

        # THEN it fails, with fq's ERROR line in the metrics and the reason
        assert result.exit_code == FAIL
        file_metrics = result.metrics["files"][0]
        assert file_metrics["status"] == "fail"
        assert file_metrics["records"] == 2
        assert file_metrics["n_errors"] == 1
        assert "[S005] ConsistentSeqQualValidator" in file_metrics["errors"][0]
        assert "\x1b[" not in file_metrics["errors"][0]  # fq's color codes are stripped
        assert result.stderr.startswith("s.fastq.gz: ")
        assert "[S005]" in result.stderr

    def test_truncated_gzip_fails(self, run_check, fake_fq, log, tmp_path):
        # GIVEN a good R1 and an R2 whose gzip stream fq can't read
        touch(tmp_path / "s_R1.fastq.gz", tmp_path / "s_R2.fastq.gz")
        fake_fq({"s_R1.fastq.gz": (log("good.log"), 0), "s_R2.fastq.gz": (log("truncated_gzip.log"), 1)})

        result = run_check("s_R1.fastq.gz", "s_R2.fastq.gz")

        # THEN only R2 fails (fq started on a readable file, so this is a
        # verdict about the file, not an error)
        assert result.exit_code == FAIL
        assert [f["status"] for f in result.metrics["files"]] == ["pass", "fail"]
        assert result.metrics["files"][1]["records"] is None
        assert "s_R2.fastq.gz: fq lint could not parse the file" in result.stderr
        assert "corrupt deflate stream" in result.stderr

    def test_not_gzip_fails(self, run_check, fake_fq, log, tmp_path):
        touch(tmp_path / "s.fastq.gz")
        fake_fq({"s.fastq.gz": (log("not_gzip.log"), 1)})

        result = run_check("s.fastq.gz")

        assert result.exit_code == FAIL
        assert "invalid gzip header" in result.stderr

    def test_missing_mate_is_an_error(self, run_check, fake_fq, log, tmp_path):
        touch(tmp_path / "s_R1.fastq.gz")
        calls = fake_fq({"s_R1.fastq.gz": (log("good.log"), 0)})

        result = run_check("s_R1.fastq.gz", "s_R2.fastq.gz")

        # THEN fq isn't run on the missing file, and no metrics are written
        assert calls == ["s_R1.fastq.gz"]
        assert result.exit_code == ERROR
        assert result.stdout == ""
        assert result.stderr.strip() == "s_R2.fastq.gz: file not found or not readable"

    def test_error_keeps_the_other_mates_fail_reason(self, run_check, fake_fq, log, tmp_path):
        touch(tmp_path / "s_R1.fastq.gz")
        fake_fq({"s_R1.fastq.gz": (log("bad_record.log"), 1)})

        result = run_check("s_R1.fastq.gz", "s_R2.fastq.gz")

        assert result.exit_code == ERROR
        assert "[S005]" in result.stderr
        assert "s_R2.fastq.gz: file not found" in result.stderr

    def test_fq_stopped_by_a_signal_is_an_error(self, run_check, fake_fq, tmp_path):
        # GIVEN fq killed partway (e.g. out of memory): only its startup logged
        touch(tmp_path / "s.fastq.gz")
        startup = "INFO fq::commands::lint: fq-lint start\nINFO fq::commands::lint: starting validation\n"
        fake_fq({"s.fastq.gz": (startup, -9)})

        result = run_check("s.fastq.gz")

        assert result.exit_code == ERROR
        assert "stopped by signal 9" in result.stderr

    def test_fq_that_cannot_start_is_an_error(self, run_check, fake_fq, tmp_path):
        touch(tmp_path / "s.fastq.gz")
        fake_fq({"s.fastq.gz": ("/bin/sh: 1: fq: Exec format error\n", 126)})

        result = run_check("s.fastq.gz")

        assert result.exit_code == ERROR
        assert "fq lint did not start (exit 126)" in result.stderr

    def test_fq_not_installed_is_an_error(self, run_check, check, monkeypatch, tmp_path):
        touch(tmp_path / "s.fastq.gz")
        monkeypatch.setattr(check, "fq_available", lambda: False)

        result = run_check("s.fastq.gz")

        assert result.exit_code == ERROR
        assert result.stderr.strip() == check.FQ_INSTALL_HINT

    def test_more_than_two_files_is_an_error(self, run_check, fake_fq):
        fake_fq({})

        result = run_check("a.fastq.gz", "b.fastq.gz", "c.fastq.gz")

        assert result.exit_code == ERROR
        assert "Expected 1 or 2 fastq files" in result.stderr
