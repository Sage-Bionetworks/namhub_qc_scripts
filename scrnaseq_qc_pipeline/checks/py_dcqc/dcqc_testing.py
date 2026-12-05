"""Helpers for the pytest tests in each check's test/ folder: run a check
image the way nf-dcqc does, and write small test inputs.

The fixtures that build the image and run it are in conftest.py.
"""
from __future__ import annotations

import gzip
import io
import json
import os
import random
import subprocess
import tarfile
from dataclasses import dataclass
from pathlib import Path
from typing import List, Optional

PASS, FAIL, ERROR = 0, 1, 2


@dataclass
class Result:
    exit_code: Optional[int]
    stdout: str
    stderr: str

    @property
    def metrics(self) -> dict:
        return json.loads(self.stdout)


def run_image(image: str, workdir: Path, filenames: List[str]) -> Result:
    """Run /app/run.py in the image exactly as nf-dcqc does: as the calling
    user, in the working directory, with stdout, stderr and the exit code
    written to std_out.txt, std_err.txt and exit_code.txt.

    After exit 0 or 1, stdout must be empty or one JSON object -- the rule
    py-dcqc's compute_status_with_json_metrics applies; anything else would
    be an ERROR there."""
    workdir = workdir.resolve()
    command = " ".join(["python3", "/app/run.py", *(f"'{name}'" for name in filenames)])
    wrapped = f"( ({command}) > std_out.txt 2> std_err.txt; echo $? > exit_code.txt ) || true"
    user = f"{os.getuid()}:{os.getgid()}"
    subprocess.run(
        ["docker", "run", "--rm", "-u", user, "-v", f"{workdir}:{workdir}", "-w", str(workdir),
         image, "/bin/bash", "-euo", "pipefail", "-c", wrapped],
        check=True, capture_output=True,
    )

    def read(name: str) -> str:
        path = workdir / name
        return path.read_text() if path.exists() else ""

    code = read("exit_code.txt").strip()
    result = Result(int(code) if code.isdigit() else None, read("std_out.txt"), read("std_err.txt"))
    if result.exit_code in (PASS, FAIL) and result.stdout.strip():
        try:
            is_object = isinstance(result.metrics, dict)
        except ValueError:
            is_object = False
        assert is_object, f"stdout is neither empty nor one JSON object (py-dcqc would report ERROR):\n{result.stdout[:500]}"
    return result


# --- Input generators -------------------------------------------------------


def write_fastq_gz(path: Path, n_reads: int = 500, read_len: int = 75, seed: int = 1,
                   mate: Optional[int] = None) -> Path:
    """Random reads with Phred+33 qualities Q30-Q40. With mate=1/2, read
    names get /1, /2.

    The qualities include '?' (Q30), below '@': with only high characters
    such as all 'I', FastQC guesses the old Phred+64 encoding and reads them
    as Q9. FastQC calls any sequence over 0.1% of the reads overrepresented,
    so use at least 1000 reads where that module should pass."""
    rng = random.Random(seed)
    suffix = f"/{mate}" if mate else ""
    with gzip.open(path, "wt") as fh:
        for i in range(n_reads):
            seq = "".join(rng.choice("ACGT") for _ in range(read_len))
            qual = "".join(rng.choice("?@ABCDEFGHI") for _ in range(read_len))
            fh.write(f"@read{i}{suffix}\n{seq}\n+\n{qual}\n")
    return path


def write_truncated_gz(source: Path, path: Path) -> Path:
    """A copy of a .gz file with its second half cut off, so gzip reports an
    unexpected end of file."""
    data = source.read_bytes()
    path.write_bytes(data[: len(data) // 2])
    return path


def write_not_gzip(path: Path) -> Path:
    """A file with a .gz name that isn't gzip at all."""
    path.write_bytes(b"this is not a gzip file\n" * 20)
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
