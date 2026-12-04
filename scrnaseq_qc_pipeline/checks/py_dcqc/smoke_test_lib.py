"""Shared helpers for the per-check smoke tests in <check>/test/smoke_test.py.

Each smoke test runs an already-built check image on small inputs it
generates itself, the way nf-dcqc runs it, and checks the exit code (and,
where it matters, the metrics). Only the Python standard library and Docker
are needed, so a GitHub runner can run it as-is.

Convention, for every folder in checks/py_dcqc/ that has a Dockerfile:
  <check>/test/smoke_test.py --image IMAGE
exits 0 if every case passed, 1 if any failed (each case is printed), and 2
if the image doesn't exist.
"""
from __future__ import annotations

import argparse
import gzip
import io
import json
import os
import random
import shutil
import subprocess
import sys
import tarfile
import tempfile
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable, List, Optional

PASS, FAIL, ERROR = 0, 1, 2


@dataclass
class Result:
    exit_code: Optional[int]
    stdout: str
    stderr: str

    def metrics(self) -> dict:
        return json.loads(self.stdout)


@dataclass
class Case:
    """One run of the check. setup(workdir) writes the inputs and returns the
    filenames to pass to run.py. check(result) may raise AssertionError for
    anything beyond the exit code."""
    name: str
    setup: Callable[[Path], List[str]]
    expect_exit: int
    check: Optional[Callable[[Result], None]] = None
    notes: List[str] = field(default_factory=list)


def run_check(image: str, workdir: Path, filenames: List[str]) -> Result:
    """Run /app/run.py in the image exactly as nf-dcqc does: as the calling
    user, in the working directory, with stdout, stderr and the exit code
    written to std_out.txt, std_err.txt and exit_code.txt."""
    command = " ".join(["python3", "/app/run.py", *(f"'{name}'" for name in filenames)])
    wrapped = f"( ({command}) > std_out.txt 2> std_err.txt; echo $? > exit_code.txt ) || true"
    user = f"{os.getuid()}:{os.getgid()}" if hasattr(os, "getuid") else "0:0"
    subprocess.run(
        ["docker", "run", "--rm", "-u", user, "-v", f"{workdir}:{workdir}", "-w", str(workdir),
         image, "/bin/bash", "-euo", "pipefail", "-c", wrapped],
        check=True,
    )

    def read(name: str) -> str:
        path = workdir / name
        return path.read_text() if path.exists() else ""

    code = read("exit_code.txt").strip()
    return Result(int(code) if code.isdigit() else None, read("std_out.txt"), read("std_err.txt"))


def main(cases: List[Case], description: str) -> int:
    p = argparse.ArgumentParser(description=description)
    p.add_argument("--image", required=True, help="The built check image to test, e.g. qc-fastqc:test")
    p.add_argument("--keep", action="store_true", help="Keep the working directory (its path is printed)")
    args = p.parse_args()

    inspect = subprocess.run(["docker", "image", "inspect", args.image], capture_output=True, text=True)
    if inspect.returncode != 0:
        print(f"Image {args.image} not found -- build it first. {inspect.stderr.strip()}", file=sys.stderr)
        return 2

    # Under the current directory, not the system temp folder: Docker Desktop
    # on macOS can only mount folders it shares, and the checkout always is.
    root = Path(tempfile.mkdtemp(prefix="smoke_test_", dir=Path.cwd())).resolve()
    failures = 0
    try:
        for case in cases:
            workdir = root / case.name
            workdir.mkdir()
            result = run_check(args.image, workdir, case.setup(workdir))
            problems = []
            if result.exit_code != case.expect_exit:
                problems.append(f"exit code {result.exit_code}, expected {case.expect_exit}")
            elif case.check:
                try:
                    case.check(result)
                except (AssertionError, ValueError, KeyError) as exc:
                    problems.append(f"{type(exc).__name__}: {exc}")
            if case.expect_exit == ERROR and result.exit_code == ERROR and not result.stderr.strip():
                problems.append("exit 2 with no reason on stderr")
            if case.expect_exit in (PASS, FAIL) and result.exit_code == case.expect_exit and result.stdout.strip():
                # The same rule as py-dcqc's compute_status_with_json_metrics:
                # after a pass or fail, stdout is either empty or one JSON
                # object; anything else turns the test into an ERROR there.
                try:
                    is_object = isinstance(result.metrics(), dict)
                except ValueError:
                    is_object = False
                if not is_object:
                    problems.append("stdout is not empty and not one JSON object (py-dcqc would report ERROR)")

            status = "ok  " if not problems else "FAIL"
            print(f"[{status}] {case.name} (expect exit {case.expect_exit})")
            if problems:
                failures += 1
                for problem in problems:
                    print(f"       {problem}")
                print(f"       stderr: {result.stderr.strip()[-500:]}")
                print(f"       stdout: {result.stdout.strip()[:500]}")
    finally:
        if args.keep:
            print(f"working directory kept: {root}")
        else:
            shutil.rmtree(root, ignore_errors=True)

    print(f"{len(cases) - failures}/{len(cases)} cases passed")
    return 1 if failures else 0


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


def expect(condition: bool, message: str) -> None:
    if not condition:
        raise AssertionError(message)


def run(cases: List[Case], description: str) -> None:
    sys.exit(main(cases, description))
