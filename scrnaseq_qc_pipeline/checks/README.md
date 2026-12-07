# `checks/py_dcqc/` vs `checks/repo_scripts/`

Two categories, and the split is **not** simply "wraps a tool" vs. "doesn't."
It follows py-dcqc's own real distinction between internal and external tests
(see [Sage-Bionetworks-Workflows/py-dcqc#96](https://github.com/Sage-Bionetworks-Workflows/py-dcqc/pull/96),
"Internal and External Tests"): **where does the business logic run** —
inside py-dcqc's own Python process, or as a separately-invoked
command/container. (Folder names here avoid py-dcqc's own "internal"/
"external" vocabulary on purpose — see why under `repo_scripts/` below.)

## `py_dcqc/` — genuine py-dcqc `ExternalBaseTest` candidates

A check belongs here only if it satisfies **all** of:
- It wraps an external tool, or is pure computation with no network/tool
  dependency at all.
- It needs nothing but the file(s) already staged on disk — no network
  call, no credentials, at runtime.
- Its business logic runs as its own process (a container nf-dcqc would
  invoke), judged only by exit code + stdout + stderr.

These follow the real py-dcqc contract: no `ENTRYPOINT`/`CMD` in the
Dockerfile, invoked with bare filenames relative to the working directory,
a 3-way exit code (`0` pass / `1` fail — a genuine tool-native verdict /
`2` error — the check itself couldn't run), metrics as one JSON object on
stdout, a short reason on stderr. See `scrnaseq_common.py`'s `DCQC_PASS`/
`DCQC_FAIL`/`DCQC_ERROR`/`emit_dcqc_metrics`/`emit_dcqc_reason`, and each
check's own `run.py` docstring for its specific exit-code mapping. (This
module was renamed from `qc_common.py` — that name now belongs to the
repo-root `qc_common/` package shared across the other pipelines; the two
are unrelated and were colliding in name only.)

Current members: `fq_lint`, `fastqc`, `kraken2_qc`, `matrix_content_qc`.

`matrix_content_qc` takes one tar archive holding barcodes/features/matrix
(GEO's `*_filtered_feature_bc_matrix.tar.gz` works as-is; for loose files,
`../package_matrix.py` builds one from Synapse file entities and uploads it, as a
step before py-dcqc), so py-dcqc can run it on a single file.
It still accepts the three files directly, for use outside py-dcqc.

The matching py-dcqc test classes (`FqLintTest`, `FastqcTest`,
`Kraken2QcTest`, `MatrixContentQcTest`, the `compute_status()` override that reads the stdout
metrics, and the `FastqSuite`/`CellrangerMatrixTarSuite` entries) are in
`py_dcqc_integration/`, with a patch for py-dcqc.

### Tests: `<check>/test/test_<check>.py` (pytest)

Every folder in `py_dcqc/` that has a `Dockerfile` also has a `test/`
folder with pytest tests for that check's `run.py`. They test the Python
code only, with no Docker: each test calls the check's `main()` in a
temporary working directory, with bare filenames as nf-dcqc passes them,
and checks the exit code, the metrics and the reason. The images
themselves are tested separately, once they're built. From the repo root:

```
pip install -r scrnaseq_qc_pipeline/checks/py_dcqc/requirements-test.txt
pytest scrnaseq_qc_pipeline/checks/py_dcqc/fastqc     # one check
pytest scrnaseq_qc_pipeline/checks/py_dcqc            # all of them
```

- The tools a check wraps (fq, FastQC, MultiQC, Kraken2) aren't installed
  outside the images, so the tests replace those calls with the tool's
  output recorded from the image, kept in `<check>/test/data/` (each test
  module's docstring lists its files). `matrix_content_qc` is plain Python
  and runs on matrices its tests write.
- If a tool's version changes in a Dockerfile, re-record its outputs.
- After exit 0 or 1, stdout must be empty or one JSON object: the rule
  py-dcqc applies (anything else would be an ERROR there). Every test checks
  this.

The fixtures (`check`, `run_check`, `test_data`) are in
`py_dcqc/conftest.py`; the helpers are in `py_dcqc/testing_helpers.py`. A new
check adds `test/test_<check>.py` (the name must be unique across checks).

Each check's `docker_test/` folder has tests for its built image. They
write their input files, then run the real image on them the way nf-dcqc
does (the `run_image` fixture). CI runs them before it pushes the image;
to run them locally, build the image and give its name:

```bash
DCQC_IMAGE=qc-fastqc pytest scrnaseq_qc_pipeline/checks/py_dcqc/fastqc/docker_test
```

Without `DCQC_IMAGE`, they are errors. `fastqc`'s image tests: good pair,
with the MultiQC 1.14 metrics (0), good single file (0), identical reads
(1), good + truncated gzip (1), not gzip (1), missing mate (2). Each run
has a 600 s limit, so a FastQC hang is a failure.

| Check | Tests (expected exit code) |
|---|---|
| `fq_lint` | good pair (0), good single file (0), record whose quality is shorter than its sequence (1), good + truncated gzip (1), not gzip (1), missing mate (2), missing mate + the other's FAIL (2, both reasons), fq stopped by a signal (2), fq can't start (2), fq not installed (2), 3 files (2) |
| `fastqc` | good pair, with all 10 modules, the R1/R2 comparison and the MultiQC metrics present (0), MultiQC run on FastQC's output, identical reads, so modules FAIL (1), good + truncated gzip (1), not gzip (1), missing mate (2), FastQC interrupted (2), MultiQC failing (0, error in the metrics), ENA registry comparison, unreadable ENA metadata (0, error in the metrics), FastQC not installed (2), 3 files (2) |
| `kraken2_qc` | good pair, human and unclassified reads (0), expected species reported, expected species absent (0), good + truncated gzip (1), not gzip (1), Kraken2 rejecting a file (1), out of memory (2), stopped by a signal (2), missing mate (2), missing mate + the other's FAIL (2, both reasons), no database (2), Kraken2 not installed (2), 3 files (2) |
| `matrix_content_qc` | good archive, with exact expected numbers (0), no counts (1), not an archive (1), missing file (2), the three files instead of an archive (0), unparseable matrix (1, empty metrics), CellRanger output class recorded, 2 files (2) |

### Published images

`.github/workflows/publish-py-dcqc-images.yml` builds one image for each
folder with a `Dockerfile` in the directories listed in `PY_DCQC_DIRS`.
The image name is the folder name only, for example
`ghcr.io/sage-bionetworks/namhub_qc_scripts/fastqc:<release_tag>`. The
parent directory is not part of the name.

Thus, each check folder name must be unique across all `PY_DCQC_DIRS`
directories. If two directories have a folder with the same name, the
workflow stops in the "Find Docker Folders" step and shows the duplicate
names. To fix it, rename one of the folders.

## Decided: `fastqc`/`kraken2_qc`/`fastq_aggregate`/`multiqc` merged into `raw_read_qc`

These four used to be separate checks. andrewelamb's PR #1 review
(2026-11-03) found that two of them could never actually work as
independent py-dcqc tests: py-dcqc runs every `ExternalBaseTest` in its own
isolated container with only its own target file(s) staged, so
- **`fastq_aggregate`** (needs every mate file's FastQC summary) and
- **`multiqc`** (scans the working directory for FastQC/Kraken2 output that
  other tools already wrote)

could never see another test's output — there was no file-passing mechanism
between separate py-dcqc containers to begin with, so the "documented
deviation" each carried before this wasn't just a cardinality quirk, it was
a hard blocker. The only way to keep this functionality inside py-dcqc at
all was to put the tools that *produce* the needed files (`fastqc`,
`kraken2_qc`) in the same container as the ones that *consume* them. The
same review also flagged `kraken2_qc`'s runtime database download as a
separate py-dcqc violation ("the tool must not download data when it
runs") — fixed in the same merge by baking Kraken2's full Standard-8 index
into the image at build time instead.

## Decided (2026-11-16): `raw_read_qc` split into `fastqc` and `kraken2_qc`

The merged check ran Kraken2 (a 16 GB image) just to give a FastQC verdict,
and Kraken2 only ever reports information. It is now two checks, each
running its tools once, on 1–2 mate fastq files (a py-dcqc
SingleTarget/PairedTarget):

- **`fastqc`**: FastQC per mate, the R1/R2 read-count comparison (plus the
  optional ENA-registry comparison), and MultiQC over that FastQC output.
  It gives the verdict: FAIL when a FastQC module FAILs or FastQC can't
  process a file. MultiQC stays here because it can only summarize output
  from its own container; all its numbers go into the metrics.
- **`kraken2_qc`**: Kraken2 per mate against the baked-in Standard-8
  database. Metrics only: species never makes it fail. It fails only when
  Kraken2 can't process a file.

The MultiQC report no longer has a Kraken2 section. Kraken2's numbers are
in `kraken2_qc`'s own metrics, and reports are built downstream from all
the checks' metrics. See each check's `run.py` docstring for the full
exit-code contract.

## `repo_scripts/` — our own scripts, our own contract

**Important: this is not the same thing as py-dcqc's own `InternalBaseTest`.**
A real py-dcqc internal test has *no* separate script or container at all —
its Python code is contributed directly into py-dcqc's own package, and
`dcqc compute-test` calls it as a plain method in-process. There is no
third py-dcqc category for "a standalone script that isn't merged into
py-dcqc's codebase" — if logic needs to run as its own process, py-dcqc
calls that an *external* test, full stop, regardless of whether it wraps a
tool. That's exactly why this folder isn't called `internal/`: nothing in
it is a py-dcqc internal test, and naming it that way invited exactly that
confusion.

Everything in this folder is a check that:
- Could, in principle, become a real `InternalBaseTest` (pure Python, no
  tool) **only by contributing that code into py-dcqc's own repository** —
  which this project has explicitly not done, so as a standalone script of
  ours it doesn't fit py-dcqc's internal category either; **or**
- Needs credentials or does its own file staging (`matrix_download`,
  `synapse_fastq_download`, `fastq_download`) — which no py-dcqc test of
  either kind is allowed to do. Under real py-dcqc, Synapse/URL file
  staging isn't a test at all; it's handled automatically by py-dcqc's own
  `File.stage()` before any test runs, keyed off the file's registered
  `syn://`/HTTPS URL. There's no py-dcqc test to write for this.

So `repo_scripts/` really means: **our own scripts, run by our own tooling,
living outside py-dcqc's world entirely** — not a py-dcqc test category.
They keep this repo's original `--output <findings.json>` contract (see
`scrnaseq_common.write_findings_json`), not the dcqc exit-code contract, since
they were never going to be judged by `dcqc compute-test` in the first
place. The plan is to run these via this repo's **own** Nextflow pipeline
(separate from nf-dcqc) once that's built — not to make them py-dcqc tests.

Current members: `matrix_download`, `synapse_fastq_download`,
`fastq_download`, `fastq_resolution`, `geo_metadata_fetch`,
`geo_annotation_check`.

## Decided: `fastq_download`'s comparison half and `geo_annotation_check` stay in `repo_scripts/`

Both satisfy the `py_dcqc/` membership bullets on paper — `fastq_download`'s
size/md5-against-ENA comparison, and `geo_annotation_check`'s diff of two
already-fetched JSON dicts, are each pure computation over already-staged
data with no network or credentials at runtime. But satisfying the
criteria isn't the same as being worth moving: neither check is actually
going to run through py-dcqc/nf-dcqc in practice, so reclassifying them
into `py_dcqc/` would just relocate the code without changing how either
one is invoked. Decision: leave both where they are. `fastq_download`
stays a single hybrid script (fetch + comparison, unsplit); `geo_annotation_check`
stays in `repo_scripts/`.
