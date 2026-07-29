# Reproducible Isoform Analysis

A public, evidence-first portfolio project for reproducible transcript-level
quantification, differential transcript usage (DTU), cross-cohort validation,
and RNA-target prioritisation.

The repository separates two kinds of evidence:

1. **Portable Concept Track** — a deterministic Python demonstration that
   generates transparent transcript counts, TPM-like abundance, PCA
   coordinates, transcript proportions, and leave-one-cohort-out folds.
2. **Real Workflow Track** — Snakemake orchestrates
   `FASTQ → FastQC → Salmon → MultiQC → transcript matrix`, followed by
   `tximport → DRIMSeq → stageR` in R.

The concept track is runnable without bioinformatics dependencies. It is not
presented as evidence that Salmon, DRIMSeq, or stageR has run.

## Architecture

```mermaid
flowchart LR
    S["Sample metadata"] --> F["Synthetic or configured FASTQ"]
    R["Reference transcriptome"] --> I["Salmon index"]
    F --> Q["FastQC"]
    F --> A["Salmon quantification"]
    I --> A
    Q --> M["MultiQC"]
    A --> M
    A --> X["Transcript matrices"]
    X --> P["PCA and proportions"]
    X --> D["tximport → DRIMSeq → stageR"]
    D --> C["Cross-cohort candidate evidence"]
```

## Repository map

```text
.
├── analysis/
│   ├── python/                 # dependency-free concept analysis
│   └── R/                      # tximport, DRIMSeq, stageR, figures
├── config/                     # samples and workflow configuration
├── data/reference/             # tiny synthetic reference
├── docs/
│   ├── adr/                    # architectural decisions
│   └── case_studies/           # generic technical case studies
├── environments/               # Workflow Driver environment
├── results/portable_demo/      # selected reproducible demo evidence
├── scripts/                    # runnable repository entry points
├── tests/                      # standard-library tests
└── workflow/                   # Snakefile, rule envs, helper scripts
```

## Environment ownership

This repository intentionally uses two environment managers:

| Layer | Manager | Scope |
|---|---|---|
| Project Python | uv | portable demo, helper scripts, tests, `uv.lock` |
| Workflow Driver | mamba | Snakemake, Conda, Graphviz, Snakedeploy |
| Rule environments | Snakemake + mamba | FastQC/MultiQC, Salmon, rule Python |
| DTU environment | mamba | R, tximport, DRIMSeq, stageR, ggplot2 |

See [`docs/environment_strategy.md`](docs/environment_strategy.md) and
[`ADR 0001`](docs/adr/0001-split-python-and-bioinformatics-environments.md).

Supported targets are local macOS Apple Silicon (`osx-arm64`) and Linux x86_64
(`linux-64`) for CI/HPC. Native Windows is outside the supported scope.

## Quick start: portable concept track

Requirements: uv 0.10 or 0.11 and an installed Python compatible with
`pyproject.toml`.

```bash
uv sync --locked
uv run --locked python scripts/run_portable_demo.py
uv run --locked python -m unittest discover -s tests -v
uv run --locked python scripts/validate_repository.py
```

Or run the same checks through Make:

```bash
uv run --locked make validate
```

Selected outputs:

- `results/portable_demo/transcript_counts.tsv`
- `results/portable_demo/transcript_tpm.tsv`
- `results/portable_demo/pca_coordinates.tsv`
- `results/portable_demo/dtu_effect_sizes.tsv`
- `results/portable_demo/pca.svg`
- `results/portable_demo/GENE1_isoform_proportions.svg`
- `results/portable_demo/leave_one_cohort_out_folds.tsv`

GENE1 is a designed DTU-like positive control: gene-level abundance remains
approximately stable while its transcript proportions switch. GENE2 is a
DGE-like control: gene-level abundance increases while transcript proportions
remain stable.

## Workflow Driver

Create the isolated Snakemake driver:

```bash
mamba env create -f environments/workflow-driver.yml
mamba run -n isoform-workflow-driver snakemake --version
```

On macOS Apple Silicon, reproduce the already verified package builds with:

```bash
mamba create \
  --name isoform-workflow-driver \
  --file environments/locks/workflow-driver-osx-arm64.txt
```

Parse, lint, dry-run, and generate the DAG without installing rule software:

```bash
mamba run -n isoform-workflow-driver \
  snakemake --snakefile workflow/Snakefile --lint

mamba run -n isoform-workflow-driver \
  snakemake --snakefile workflow/Snakefile --cores 1 --dry-run

make dag
```

`dry-run` validates planned jobs; it does not establish that FastQC, Salmon, or
MultiQC executed.

## Real toy workflow

This is the next milestone after the driver and DAG have been inspected:

```bash
mamba run -n isoform-workflow-driver \
  snakemake \
  --snakefile workflow/Snakefile \
  --cores 4 \
  --software-deployment-method conda \
  --conda-frontend mamba \
  --printshellcmds \
  --rerun-incomplete
```

The bundled reads and transcriptome are deliberately tiny. They test workflow
plumbing rather than biological performance. Replace paths and samples in
[`config/config.yaml`](config/config.yaml) and
[`config/samples.tsv`](config/samples.tsv) before using public real data.

## DTU track

After successful Salmon quantification:

```bash
mamba env create -f analysis/R/environment.yml
mamba run -n isoform-dtu Rscript analysis/R/01_import_salmon.R
mamba run -n isoform-dtu Rscript analysis/R/02_dtu_drimseq_stager.R
mamba run -n isoform-dtu Rscript analysis/R/03_visualise_isoforms.R
```

The analysis keeps effect size (`delta_transcript_proportion`) beside
stage-wise adjusted p-values. Biological replication, annotation completeness,
sample size, and short-read ambiguity remain interpretation constraints.

## Technical documentation

- [`analysis_concepts.md`](docs/analysis_concepts.md) distinguishes DGE, DTE,
  DTU, exon usage, and event-level splicing.
- [`workflow_dag.md`](docs/workflow_dag.md) maps Snakemake rules to execution.
- [`ml_experiment_design.md`](docs/ml_experiment_design.md) defines
  leave-one-cohort-out validation and leakage controls.
- [`prediction_to_validation.md`](docs/prediction_to_validation.md) connects
  isoform evidence to experimental validation.
- [`RNA therapeutic case study`](docs/case_studies/rna_therapeutic_target_prioritisation.md)
  is a design exercise, not a therapeutic-development claim.

## Evidence policy

Update [`PROJECT_STATUS.md`](PROJECT_STATUS.md) only after recording:

- date and exact command;
- environment and relevant versions;
- exit status;
- outputs inspected;
- interpretation and remaining limitations.

Scaffolds, portable demonstrations, dry-runs, and real tool executions are
different evidence classes. The repository does not contain patient-level,
controlled-access, credential, or token data.

## License

[MIT](LICENSE)
