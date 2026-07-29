#!/usr/bin/env python3
"""Validate the repository's required learning artifacts and safety contract."""

from __future__ import annotations

import csv
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]

REQUIRED_FILES = (
    "README.md",
    "PROJECT_STATUS.md",
    "CONTEXT.md",
    "pyproject.toml",
    "uv.lock",
    "config/config.yaml",
    "config/samples.tsv",
    "environments/workflow-driver.yml",
    "environments/locks/README.md",
    "environments/locks/workflow-driver-osx-arm64.txt",
    "workflow/Snakefile",
    "analysis/R/01_import_salmon.R",
    "analysis/R/02_dtu_drimseq_stager.R",
    "analysis/R/03_visualise_isoforms.R",
    "docs/analysis_concepts.md",
    "docs/environment_strategy.md",
    "docs/adr/0001-split-python-and-bioinformatics-environments.md",
    "docs/evidence/2026-07-29-environment-and-dag.md",
    "docs/ml_experiment_design.md",
    "docs/prediction_to_validation.md",
    "docs/case_studies/rna_therapeutic_target_prioritisation.md",
    "results/portable_demo/dtu_effect_sizes.tsv",
    "results/portable_demo/pca.svg",
    "results/portable_demo/GENE1_isoform_proportions.svg",
)

FORBIDDEN_TRACKED_SUFFIXES = (
    ".bam",
    ".cram",
    ".fastq.gz",
    ".fq.gz",
    ".vcf.gz",
)

FORBIDDEN_PUBLIC_TERMS = (
    "ribo" + "-linc",
    "ribo" + "cure",
)


def validate() -> list[str]:
    errors: list[str] = []
    missing = [relative for relative in REQUIRED_FILES if not (ROOT / relative).is_file()]
    if missing:
        errors.append("Missing required files: " + ", ".join(missing))

    sample_path = ROOT / "config" / "samples.tsv"
    if sample_path.is_file():
        with sample_path.open(encoding="utf-8", newline="") as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        required_columns = {"sample_id", "condition", "cohort", "replicate"}
        if not rows or not required_columns.issubset(rows[0]):
            errors.append("Sample sheet is empty or lacks required columns")
        elif len({row["sample_id"] for row in rows}) != len(rows):
            errors.append("Sample identifiers are not unique")
        if {row["condition"] for row in rows} != {"control", "treated"}:
            errors.append("Toy sample sheet must contain control and treated conditions")
        if len({row["cohort"] for row in rows}) < 3:
            errors.append("Toy sample sheet must contain at least three cohorts")

    for path in ROOT.rglob("*"):
        if not path.is_file():
            continue
        relative = path.relative_to(ROOT)
        if any(
            part in {".git", ".venv", "__pycache__", "local-notes"}
            for part in relative.parts
        ):
            continue
        if any(path.name.endswith(suffix) for suffix in FORBIDDEN_TRACKED_SUFFIXES):
            errors.append(f"Potential raw/large data file in repository: {path}")
        if path.suffix.lower() in {".md", ".py", ".r", ".toml", ".yaml", ".yml"}:
            text = path.read_text(encoding="utf-8").lower()
            found = [term for term in FORBIDDEN_PUBLIC_TERMS if term in text]
            if found:
                errors.append(
                    f"Position-specific public term in {relative}: {', '.join(found)}"
                )
    return errors


def main() -> None:
    errors = validate()
    if errors:
        for error in errors:
            print(f"ERROR: {error}", file=sys.stderr)
        raise SystemExit(1)
    print(f"Repository contract validated: {len(REQUIRED_FILES)} required files present.")


if __name__ == "__main__":
    main()
