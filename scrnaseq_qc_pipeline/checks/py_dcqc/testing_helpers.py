"""Helpers for the pytest tests in each check's test/ folder.

The tests call each check's run.py main() directly -- no Docker. Calls to
the tool a check wraps (fq, FastQC, MultiQC, Kraken2) are replaced with
that tool's output as recorded from the check's image, kept in the check's
test/data/ folder. The images themselves are tested separately, after
they're built, by the tests in each check's docker_test/ folder: they run
the real image on input files the helpers below write.

The fixtures (check, run_check, test_data, run_image) are in conftest.py.
"""
from __future__ import annotations

import gzip
import importlib.util
import io
import json
import os
import random
import shlex
import subprocess
import tarfile
import uuid
from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path
from types import ModuleType

PASS, FAIL, ERROR = 0, 1, 2


@dataclass
class Result:
    exit_code: int
    stdout: str
    stderr: str

    @property
    def metrics(self) -> dict:
        return json.loads(self.stdout)


# The run_image fixture in conftest.py: run(*args, timeout=600) -> Result.
RunImage = Callable[..., Result]


def load_check(check_dir: Path) -> ModuleType:
    """Import <check_dir>/run.py as module "<check>_run" (each check's file
    is called run.py, so they need distinct module names)."""
    spec = importlib.util.spec_from_file_location(f"{check_dir.name}_run", check_dir / "run.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def check_stdout(result: Result) -> None:
    """After exit 0 or 1, stdout must be empty or one JSON object -- the
    rule py-dcqc's compute_status_with_json_metrics applies; anything else
    would be an ERROR there."""
    if result.exit_code in (PASS, FAIL) and result.stdout.strip():
        try:
            is_object = isinstance(result.metrics, dict)
        except ValueError:
            is_object = False
        assert is_object, (
            f"stdout is neither empty nor one JSON object (py-dcqc would report ERROR):\n{result.stdout[:500]}"
        )


# --- Running an image -------------------------------------------------------


class ImageTimeout(Exception):
    """The container did not finish in time; it was removed."""


class ImageRunError(Exception):
    """docker run itself failed (for example, the image was not found)
    before the container's script could write exit_code.txt."""


def run_image(image: str, workdir: Path, args: list[str], timeout: float) -> Result:
    """Run /app/run.py in image the way nf-dcqc does: as the current user,
    with workdir mounted at the same path and as the working directory, and
    the exit code, stdout and stderr written to files by the container's own
    shell. Raises ImageTimeout if it doesn't finish within timeout seconds,
    and ImageRunError, with docker's stderr, if docker run itself fails."""
    command = " ".join(shlex.quote(a) for a in ["python3", "/app/run.py", *args])
    script = f"( ({command}) > std_out.txt 2> std_err.txt; echo $? > exit_code.txt ) || true"
    name = f"dcqc-test-{uuid.uuid4().hex[:12]}"
    try:
        subprocess.run(
            ["docker", "run", "--rm", "--name", name, "-u", f"{os.getuid()}:{os.getgid()}",
             "-v", f"{workdir}:{workdir}", "-w", str(workdir),
             image, "/bin/bash", "-euo", "pipefail", "-c", script],
            check=True, timeout=timeout, capture_output=True, text=True,
        )
    except subprocess.TimeoutExpired as exc:
        subprocess.run(["docker", "rm", "-f", name], capture_output=True)
        raise ImageTimeout(f"{image} did not finish within {timeout}s") from exc
    except subprocess.CalledProcessError as exc:
        raise ImageRunError(
            f"docker run failed ({exc.returncode}): {exc.stderr.strip()}"
        ) from exc
    return Result(
        exit_code=int((workdir / "exit_code.txt").read_text()),
        stdout=(workdir / "std_out.txt").read_text(),
        stderr=(workdir / "std_err.txt").read_text(),
    )


# --- Input files ------------------------------------------------------------


def touch(*paths: Path) -> None:
    """Placeholder input files: checks whose tool is replaced only need
    their inputs to exist and be readable."""
    for path in paths:
        path.write_bytes(b"")


def write_not_gzip(path: Path) -> Path:
    """A file with a .gz name that isn't gzip at all."""
    path.write_bytes(b"this is not a gzip file\n" * 20)
    return path


def _write_fastq_gz(path: Path, reads: list[tuple[str, str]]) -> Path:
    """Write (sequence, quality) records as a gzip FASTQ. mtime=0 makes the
    bytes the same on every run."""
    text = "".join(f"@read{i}\n{seq}\n+\n{qual}\n" for i, (seq, qual) in enumerate(reads))
    path.write_bytes(gzip.compress(text.encode(), mtime=0))
    return path


def write_random_fastq(path: Path, n_reads: int = 5000, length: int = 75, seed: int = 0) -> Path:
    """A good gzip FASTQ: random ACGT reads with Phred+33 qualities from 30
    to 40, as in fastqc/test/data/good_R1_fastqc_data.txt. Use a different
    seed for each mate."""
    rng = random.Random(seed)
    reads = [("".join(rng.choices("ACGT", k=length)),
              "".join(chr(33 + rng.randint(30, 40)) for _ in range(length)))
             for _ in range(n_reads)]
    return _write_fastq_gz(path, reads)


def write_identical_fastq(path: Path, n_reads: int = 500) -> Path:
    """A gzip FASTQ of one 75 bp read n_reads times, as in
    fastqc/test/data/identical_reads_fastqc_data.txt. FastQC reads its "I"
    qualities as Illumina 1.5 Q9, so the quality modules FAIL too."""
    sequence = "ACGTTGCAAGCTTCGAGCTAGGCTA" * 3
    return _write_fastq_gz(path, [(sequence, "I" * len(sequence))] * n_reads)


def write_bad_record_fastq(path: Path) -> Path:
    """A gzip FASTQ of 2 records; the second record's quality string is
    shorter than its sequence, as in fq_lint/test/data/bad_record.log."""
    return _write_fastq_gz(path, [("ACGTACGT", "I" * 8), ("ACGTACGT", "I" * 4)])


def write_truncated_gzip(path: Path, seed: int = 0) -> Path:
    """A good gzip FASTQ with its second half cut off."""
    write_random_fastq(path, seed=seed)
    data = path.read_bytes()
    path.write_bytes(data[: len(data) // 2])
    return path


def write_matrix_tar(path: Path, counts: dict, n_barcodes: int = 3,
                     genes=("MT-CO1", "GAPDH", "ACTB")) -> Path:
    """A CellRanger-style tar.gz holding barcodes.tsv.gz, features.tsv.gz and
    matrix.mtx.gz. counts maps (gene index, barcode index) -> count."""
    def gz(text: str) -> bytes:
        buf = io.BytesIO()
        with gzip.GzipFile(fileobj=buf, mode="wb") as fh:
            fh.write(text.encode())
        return buf.getvalue()

    barcodes = "".join(f"BC{i}-1\n" for i in range(n_barcodes))
    features = "".join(f"ENSG{i:011d}\t{g}\tGene Expression\n" for i, g in enumerate(genes))
    entries = "".join(f"{g + 1} {b + 1} {v}\n" for (g, b), v in sorted(counts.items()))
    matrix = (f"%%MatrixMarket matrix coordinate integer general\n%\n"
              f"{len(genes)} {n_barcodes} {len(counts)}\n{entries}")
    with tarfile.open(path, "w:gz") as tar:
        for name, text in (("barcodes.tsv.gz", barcodes), ("features.tsv.gz", features),
                           ("matrix.mtx.gz", matrix)):
            data = gz(text)
            info = tarfile.TarInfo(name)
            info.size = len(data)
            tar.addfile(info, io.BytesIO(data))
    return path
