# Environment and DAG run evidence

Date: 2026-07-29

Platform: macOS arm64

Repository state: uncommitted initial implementation

Milestone: Project Python plus Snakemake Workflow Driver

## Project Python

Commands:

```bash
UV_CACHE_DIR=/private/tmp/reproducible-isoform-analysis-uv-cache uv lock
UV_CACHE_DIR=/private/tmp/reproducible-isoform-analysis-uv-cache uv sync --locked
UV_CACHE_DIR=/private/tmp/reproducible-isoform-analysis-uv-cache \
  uv run --locked make validate
UV_CACHE_DIR=/private/tmp/reproducible-isoform-analysis-uv-cache \
  uv lock --check
```

Inspected results:

- uv used CPython 3.13.5.
- The universal `uv.lock` resolved successfully.
- The portable concept track generated all eight declared outputs.
- All 10 unit/repository tests passed.
- The repository contract found all 21 required public files.
- `uv lock --check` exited successfully.

## Workflow Driver

Creation command:

```bash
mamba env create -f environments/workflow-driver.yml
```

Inspected executables:

```text
Snakemake 9.23.1
Conda 26.5.3
Snakedeploy 0.11.0
Driver Python 3.13.14
Graphviz 14.1.2
```

The environment resolved 243 packages for `osx-arm64`. This establishes that
the driver definition resolves on this platform; it does not establish that
the rule-specific bioinformatics environments resolve.

After the executable checks, the verified environment was exported with:

```bash
mamba run -n isoform-workflow-driver \
  conda list --explicit \
  > environments/locks/workflow-driver-osx-arm64.txt
```

The explicit lock contains 243 package URLs plus five metadata lines, declares
`osx-arm64`, and contains no local path or credential. No `linux-64` lock was
generated because that platform has not yet created and inspected the driver.

## Lint

Command:

```bash
make lint
```

The first lint run identified shell commands that referenced the global
results prefix directly. A second run identified hard-coded directory
parameters. The rules were changed to derive directories from named inputs and
outputs. The final result was:

```text
Congratulations, your workflow is in a good condition!
```

## Dry-run

Command:

```bash
make dry-run
```

Snakemake resolved the following planned graph:

| Rule | Planned jobs |
|---|---:|
| `generate_toy_fastq` | 6 |
| `salmon_index` | 1 |
| `fastqc` | 6 |
| `salmon_quant` | 6 |
| `build_transcript_matrices` | 1 |
| `multiqc` | 1 |
| `all` | 1 |
| **Total** | **22** |

This was a dry-run. No synthetic FASTQ, FastQC, Salmon, MultiQC, or real
transcript-matrix output was created by Snakemake.

## DAG

Command:

```bash
make dag
```

Inspected outputs:

- `results/workflow_dag.dot` — Graphviz source, approximately 2.3 KB.
- `results/workflow_dag.svg` — rendered DAG, approximately 29 KB.

The rendered graph was inspected visually. It contains six sample-specific
FASTQ-generation branches, six FastQC jobs, one shared Salmon index, six
Salmon quantification jobs, MultiQC, transcript-matrix construction, and the
final aggregate target.

## Remaining boundary

The following were not executed in this milestone:

- FastQC;
- Salmon indexing or quantification;
- MultiQC;
- tximport;
- DRIMSeq;
- stageR.
