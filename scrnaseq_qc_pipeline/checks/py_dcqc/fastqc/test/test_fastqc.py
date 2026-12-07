"""Tests for fastqc's run.py (FastQC per file, the R1/R2 comparison and the
MultiQC report).

FastQC and MultiQC are replaced with their output recorded from the image
(FastQC 0.12.1, MultiQC 1.14), in test/data/:
  good_R1_fastqc_data.txt, good_R2_fastqc_data.txt
                          5000 random reads each: every module PASS or WARN
  identical_reads_fastqc_data.txt
                          500 copies of one read: modules FAIL
  truncated_gzip.err      FastQC's log for a gzip stream cut off halfway
  not_gzip.err            FastQC's log for a .gz file that isn't gzip
  multiqc_report.html.gz, multiqc_data.json.gz
                          MultiQC over the good pair's FastQC output (the
                          HTML trimmed to what read_multiqc_data reads)

  pytest scrnaseq_qc_pipeline/checks/py_dcqc/fastqc
"""
import gzip
import json
import shutil
from pathlib import Path

import pytest

from testing_helpers import ERROR, FAIL, PASS, touch

GOOD_PAIR = {"s_R1.fastq.gz": "good_R1_fastqc_data.txt", "s_R2.fastq.gz": "good_R2_fastqc_data.txt"}


@pytest.fixture
def fake_fastqc(check, monkeypatch, test_data):
    """Replace FastQC with fake_fastqc({filename: result}), where result is
    a recorded fastqc_data.txt name, or an exception to raise. Returns the
    list of files FastQC was run on."""
    calls = []

    def install(results):
        def run_fastqc(fastq_path, outdir):
            calls.append(fastq_path.name)
            result = results[fastq_path.name]
            if isinstance(result, Exception):
                raise result
            stem = fastq_path.name.removesuffix(".fastq.gz")
            data_txt = outdir / f"{stem}_fastqc" / "fastqc_data.txt"
            data_txt.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy(test_data / result, data_txt)
            return data_txt

        monkeypatch.setattr(check, "fastqc_available", lambda: True)
        monkeypatch.setattr(check, "run_fastqc", run_fastqc)
        return calls

    return install


@pytest.fixture
def fake_multiqc(check, monkeypatch, test_data):
    """Replace MultiQC with its recorded report on the good pair. Returns
    the list of directories MultiQC was run on."""
    calls = []

    def run_multiqc(work_dir, output_dir, report_name="multiqc_report"):
        calls.append(work_dir)
        data_dir = output_dir / f"{report_name}_data"
        data_dir.mkdir(parents=True, exist_ok=True)
        for source, dest in (("multiqc_report.html.gz", output_dir / f"{report_name}.html"),
                             ("multiqc_data.json.gz", data_dir / "multiqc_data.json")):
            dest.write_bytes(gzip.decompress((test_data / source).read_bytes()))
        return output_dir / f"{report_name}.html"

    monkeypatch.setattr(check, "run_multiqc", run_multiqc)
    return calls


def fastqc_failed(test_data: Path, log_name: str) -> RuntimeError:
    """The error run_fastqc raises when FastQC exits nonzero."""
    return RuntimeError((test_data / log_name).read_text())


class TestFastqc:
    def test_good_pair_passes_with_all_metrics(self, run_check, fake_fastqc, fake_multiqc, tmp_path):
        # GIVEN two valid mates
        touch(*(tmp_path / name for name in GOOD_PAIR))
        fake_fastqc(GOOD_PAIR)

        # WHEN the check runs on them
        result = run_check("s_R1.fastq.gz", "s_R2.fastq.gz")

        # THEN it passes
        assert result.exit_code == PASS, result.stderr
        assert result.stderr == ""
        metrics = result.metrics

        # AND every FastQC module is reported for each file, none FAIL
        files = metrics["files"]
        assert [f["fname"] for f in files] == ["s_R1.fastq.gz", "s_R2.fastq.gz"]
        for f in files:
            assert f["total_sequences"] == 5000
            assert f["sequence_length"] == 75
            assert isinstance(f["pct_gc"], int)
            assert len(f["modules"]) == 10, f["modules"]
            assert f["modules"]["Basic Statistics"] == "PASS"
            assert "FAIL" not in f["modules"].values(), f["modules"]
            assert f["n_overrepresented_sequences"] == 0

        # AND the R1/R2 read counts are compared; the ENA comparison is skipped
        assert metrics["aggregate"] == {
            "paired_fastq_parity": "Per-mate read counts: s_R1.fastq.gz=5000, s_R2.fastq.gz=5000",
            "ena_comparison": "skipped: no --ena-metadata-json given",
        }

        # AND MultiQC ran on FastQC's output, and its report is in the metrics
        multiqc = metrics["multiqc"]
        assert "error" not in multiqc, multiqc.get("error")
        assert multiqc["version"] == "1.14"
        assert set(multiqc["tables"]["multiqc_fastqc"]) == {"s_R1", "s_R2"}
        assert multiqc["tables"]["multiqc_general_stats"]["s_R1"]["fastqc.total_sequences"] == 5000
        assert multiqc["plots"]
        assert multiqc["html_data"]["fastqc_seq_content"], "per-base sequence content (HTML-only) missing"
        assert "fastqc_per_base_sequence_quality" in [s["id"] for s in multiqc["sections"]]

    def test_multiqc_runs_on_fastqc_output(self, run_check, fake_fastqc, fake_multiqc, tmp_path):
        touch(tmp_path / "s_R1.fastq.gz")
        fake_fastqc({"s_R1.fastq.gz": "good_R1_fastqc_data.txt"})

        run_check("s_R1.fastq.gz")

        assert fake_multiqc == [Path("fastqc_out")]

    def test_failed_module_fails(self, run_check, fake_fastqc, fake_multiqc, tmp_path):
        # GIVEN a file where every read is the same
        touch(tmp_path / "s.fastq.gz")
        fake_fastqc({"s.fastq.gz": "identical_reads_fastqc_data.txt"})

        result = run_check("s.fastq.gz")

        # THEN it fails on FastQC's FAIL modules, with metrics still written
        assert result.exit_code == FAIL
        file_metrics = result.metrics["files"][0]
        assert file_metrics["modules"]["Sequence Duplication Levels"] == "FAIL"
        assert file_metrics["modules"]["Per sequence GC content"] == "WARN"
        assert file_metrics["n_overrepresented_sequences"] == 1
        assert file_metrics["overrepresented_sequences"] == [{
            "sequence": "ACGTTGCAAGCTTCGAGCTAGGCTAACGTTGCAAGCTTCGAGCTAGGCTA",
            "count": 500, "pct": 100.0, "possible_source": "No Hit",
        }]
        assert result.stderr.strip() == (
            "s.fastq.gz: FastQC FAIL module(s): Per base sequence quality, Per sequence quality scores, "
            "Per base sequence content, Sequence Duplication Levels, Overrepresented sequences"
        )

    def test_truncated_gzip_fails(self, run_check, fake_fastqc, fake_multiqc, tmp_path, test_data):
        touch(tmp_path / "s_R1.fastq.gz", tmp_path / "s_R2.fastq.gz")
        fake_fastqc({"s_R1.fastq.gz": "good_R1_fastqc_data.txt",
                     "s_R2.fastq.gz": fastqc_failed(test_data, "truncated_gzip.err")})

        result = run_check("s_R1.fastq.gz", "s_R2.fastq.gz")

        # THEN only R2 has an error, cut down to FastQC's exception line
        assert result.exit_code == FAIL
        files = result.metrics["files"]
        assert "error" not in files[0]
        message = ("FastQC could not process the file: uk.ac.babraham.FastQC.Sequence.SequenceFormatException: "
                   "Ran out of data in the middle of a fastq entry.  Your file is probably truncated")
        assert files[1] == {"fname": "s_R2.fastq.gz", "error": message}
        assert result.stderr.strip() == f"s_R2.fastq.gz: {message}"

    def test_not_gzip_fails(self, run_check, fake_fastqc, fake_multiqc, tmp_path, test_data):
        touch(tmp_path / "s.fastq.gz")
        fake_fastqc({"s.fastq.gz": fastqc_failed(test_data, "not_gzip.err")})

        result = run_check("s.fastq.gz")

        assert result.exit_code == FAIL
        assert result.metrics["files"][0]["error"] == (
            "FastQC could not process the file: java.util.zip.ZipException: Not in GZIP format"
        )

    def test_missing_mate_is_an_error(self, run_check, fake_fastqc, fake_multiqc, tmp_path):
        touch(tmp_path / "s_R1.fastq.gz")
        calls = fake_fastqc({"s_R1.fastq.gz": "good_R1_fastqc_data.txt"})

        result = run_check("s_R1.fastq.gz", "s_R2.fastq.gz")

        # THEN no metrics are written, and MultiQC isn't run
        assert calls == ["s_R1.fastq.gz"]
        assert result.exit_code == ERROR
        assert result.stdout == ""
        assert result.stderr.strip() == "s_R2.fastq.gz: file not found or not readable"
        assert fake_multiqc == []

    def test_fastqc_interrupted_is_an_error(self, run_check, check, fake_fastqc, fake_multiqc, tmp_path):
        touch(tmp_path / "s.fastq.gz")
        fake_fastqc({"s.fastq.gz": check.FastqcInterrupted("FastQC was stopped by signal 9")})

        result = run_check("s.fastq.gz")

        assert result.exit_code == ERROR
        assert result.stderr.strip() == "s.fastq.gz: FastQC was stopped by signal 9"

    def test_multiqc_failure_is_recorded_without_changing_the_verdict(
        self, run_check, check, fake_fastqc, monkeypatch, tmp_path,
    ):
        touch(tmp_path / "s.fastq.gz")
        fake_fastqc({"s.fastq.gz": "good_R1_fastqc_data.txt"})

        def run_multiqc(*args, **kwargs):
            raise FileNotFoundError("Expected MultiQC report not found: multiqc_report.html")

        monkeypatch.setattr(check, "run_multiqc", run_multiqc)

        result = run_check("s.fastq.gz")

        assert result.exit_code == PASS
        assert result.metrics["multiqc"] == {"error": "Expected MultiQC report not found: multiqc_report.html"}

    def test_ena_registry_comparison(self, run_check, fake_fastqc, fake_multiqc, tmp_path):
        touch(*(tmp_path / name for name in GOOD_PAIR))
        fake_fastqc(GOOD_PAIR)
        (tmp_path / "ena_metadata.json").write_text(json.dumps(
            {"links": [{"read_count": "5000", "base_count": "750000"}] * 2}
        ))

        result = run_check("s_R1.fastq.gz", "s_R2.fastq.gz", "--ena-metadata-json", "ena_metadata.json")

        aggregate = result.metrics["aggregate"]
        assert "ena_comparison" not in aggregate
        assert aggregate["read_count_vs_ena"] == (
            "FastQC total sequences (summed across 2 file(s))=10000 vs ENA registered read_count=5000"
        )
        assert aggregate["mean_length_vs_registry"].startswith("ENA base_count/read_count implies mean length=150.0")

    def test_unreadable_ena_metadata_is_recorded(self, run_check, fake_fastqc, fake_multiqc, tmp_path):
        touch(tmp_path / "s.fastq.gz")
        fake_fastqc({"s.fastq.gz": "good_R1_fastqc_data.txt"})

        result = run_check("s.fastq.gz", "--ena-metadata-json", "missing.json")

        assert result.exit_code == PASS
        assert result.metrics["aggregate"]["ena_comparison"].startswith("error: could not read missing.json")

    def test_fastqc_not_installed_is_an_error(self, run_check, check, monkeypatch, tmp_path):
        touch(tmp_path / "s.fastq.gz")
        monkeypatch.setattr(check, "fastqc_available", lambda: False)

        result = run_check("s.fastq.gz")

        assert result.exit_code == ERROR
        assert result.stderr.strip() == check.FASTQC_INSTALL_HINT

    def test_more_than_two_files_is_an_error(self, run_check, fake_fastqc):
        fake_fastqc({})

        result = run_check("a.fastq.gz", "b.fastq.gz", "c.fastq.gz")

        assert result.exit_code == ERROR
        assert "Expected 1 or 2 fastq files" in result.stderr
