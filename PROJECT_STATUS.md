# Project status

Last reviewed: 2026-07-29

## Verified locally

### Portable Concept Track

- [x] Deterministic synthetic analysis completes.
- [x] Transcript counts and TPM-like abundance are generated.
- [x] PCA coordinates and an SVG figure are generated.
- [x] DTU effect sizes recover the designed GENE1 isoform switch.
- [x] Leave-one-cohort-out fold definitions are generated.
- [x] Unit and repository-contract tests pass.

Run evidence: [`docs/evidence/2026-07-29-environment-and-dag.md`](docs/evidence/2026-07-29-environment-and-dag.md).

## First environment milestone

- [x] `uv.lock` is current and the portable track passes through
      `uv run --locked`.
- [x] The mamba Workflow Driver is created and its key executable versions are
      inspected.
- [x] Snakemake parses and lints the workflow.
- [x] Snakemake completes a dry-run with 22 planned jobs.
- [x] Snakemake generates a DAG and Graphviz renders it.

## Implemented but not yet runtime-verified

- [ ] FastQC, Salmon, and MultiQC complete on the bundled toy inputs.
- [ ] Real Salmon transcript-count and TPM matrices are generated.
- [ ] `tximport → DRIMSeq → stageR` completes in the declared R environment.
- [ ] R creates the transcript-abundance PCA and isoform-proportion figure.

These items remain unchecked until their exact commands, environments, exit
statuses, and inspected outputs are recorded.

## Evidence classes

| Evidence class | What it establishes | What it does not establish |
|---|---|---|
| Source scaffold | Intended workflow and interfaces | Successful parsing or execution |
| Portable concept run | Deterministic analytical concepts and repository logic | Salmon or inferential DTU execution |
| Snakemake dry-run | Resolved DAG and planned jobs | Bioinformatics tool execution |
| Real toy workflow | Toolchain plumbing on synthetic data | Biological validity |
| Powered public cohort | Dataset-specific analytical evidence | Therapeutic causality |

## Claim boundary

The repository does not by itself establish practical long-read, proteomics,
clinical, or therapeutic-development experience.
