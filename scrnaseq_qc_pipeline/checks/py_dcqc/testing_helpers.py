"""Helpers for the pytest tests in each check's test/ folder.

The tests call each check's run.py main() directly -- no Docker. Calls to
the tool a check wraps (fq, FastQC, MultiQC, Kraken2) are replaced with
that tool's output as recorded from the check's image, kept in the check's
test/data/ folder. The images themselves are tested separately, after
they're built.

The fixtures (check, run_check, test_data) are in conftest.py.
"""
from __future__ import annotations

import gzip
import importlib.util
import io
import json
import tarfile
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
