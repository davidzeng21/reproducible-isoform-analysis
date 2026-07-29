# Environment strategy

## Ownership

| Layer | Owner | Contents | Evidence command |
|---|---|---|---|
| Project Python | uv | portable demo, helper scripts, tests | `uv run --locked make validate` |
| Workflow Driver | mamba | Snakemake, Conda, Graphviz, Snakedeploy | `mamba run -n isoform-workflow-driver snakemake --version` |
| Rule environments | Snakemake + mamba | FastQC/MultiQC, Salmon, minimal rule Python | `snakemake --sdm conda --conda-create-envs-only` |
| DTU environment | mamba | R, tximport, DRIMSeq, stageR, ggplot2 | `mamba run -n isoform-dtu Rscript ...` |

The unavoidable Python runtime used internally by Snakemake remains part of
the Workflow Driver. It is not a project-Python dependency.

## Supported platforms

- `osx-arm64`: local development and first environment verification.
- `linux-64`: GitHub Actions and typical HPC execution.
- Native Windows is outside the supported scope.

## Locking policy

- `uv.lock` is committed immediately and checked with `uv lock --check`.
- Human-readable mamba YAML files remain the source definitions.
- A platform-specific Conda/Snakemake pin is committed only after that exact
  platform creates the environment successfully and its key executables are
  inspected.
- An untested lock or pin is not treated as reproducibility evidence.

Verified platform locks live in [`environments/locks/`](../environments/locks/).

## Milestones

### 1. Environment and DAG

1. Run the portable demo and tests through uv.
2. Create the Workflow Driver through mamba.
3. Parse and lint the Snakefile.
4. Complete a dry-run and generate the DAG.
5. Inspect artifacts before updating `PROJECT_STATUS.md`.

### 2. Real toy workflow

Create the rule environments and execute FastQC, Salmon, MultiQC, and matrix
generation on the bundled synthetic reads.

### 3. DTU

Create the R environment and execute tximport, DRIMSeq, stageR, and the
visualisation scripts. Statistical outputs remain teaching evidence until
repeated on an appropriately powered public cohort.
