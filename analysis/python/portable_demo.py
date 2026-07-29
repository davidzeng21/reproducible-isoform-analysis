"""Deterministic, dependency-free isoform-analysis concept demonstration.

This module intentionally does not reproduce Salmon or DRIMSeq statistics. It
creates transparent transcript counts, length-normalised TPM-like abundance,
PCA coordinates, and transcript-proportion effect sizes so that repository
logic can be exercised before the real environments are installed.
"""

from __future__ import annotations

import csv
import math
from collections import defaultdict
from pathlib import Path
from typing import Iterable


TRANSCRIPTS = (
    ("GENE1_T1", "GENE1", 900),
    ("GENE1_T2", "GENE1", 1100),
    ("GENE2_T1", "GENE2", 700),
    ("GENE2_T2", "GENE2", 800),
    ("GENE3_T1", "GENE3", 1200),
    ("GENE3_T2", "GENE3", 1000),
    ("GENE4_T1", "GENE4", 650),
    ("GENE4_T2", "GENE4", 950),
)

COHORT_FACTORS = {
    "cohort_A": {"GENE1": 1.00, "GENE2": 1.00, "GENE3": 1.00, "GENE4": 1.00},
    "cohort_B": {"GENE1": 1.10, "GENE2": 0.90, "GENE3": 1.30, "GENE4": 0.85},
    "cohort_C": {"GENE1": 0.90, "GENE2": 1.15, "GENE3": 0.75, "GENE4": 1.20},
}

BASE_MODELS = {
    "GENE1": {
        "control": (1000, (0.80, 0.20)),
        "treated": (1000, (0.30, 0.70)),
    },
    "GENE2": {
        "control": (700, (0.60, 0.40)),
        "treated": (1400, (0.60, 0.40)),
    },
    "GENE3": {
        "control": (500, (0.55, 0.45)),
        "treated": (500, (0.55, 0.45)),
    },
    "GENE4": {
        "control": (450, (0.40, 0.60)),
        "treated": (450, (0.43, 0.57)),
    },
}


def read_samples(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        samples = list(csv.DictReader(handle, delimiter="\t"))
    required = {"sample_id", "condition", "cohort", "replicate"}
    if not samples:
        raise ValueError("Sample sheet is empty")
    if not required.issubset(samples[0]):
        raise ValueError(f"Sample sheet must contain: {', '.join(sorted(required))}")
    identifiers = [sample["sample_id"] for sample in samples]
    if len(identifiers) != len(set(identifiers)):
        raise ValueError("Sample identifiers must be unique")
    return samples


def generate_counts(
    samples: list[dict[str, str]],
) -> dict[str, dict[str, int]]:
    counts: dict[str, dict[str, int]] = {}
    transcripts_by_gene: dict[str, list[str]] = defaultdict(list)
    for transcript, gene, _ in TRANSCRIPTS:
        transcripts_by_gene[gene].append(transcript)

    for sample_index, sample in enumerate(samples):
        condition = sample["condition"]
        cohort = sample["cohort"]
        if condition not in {"control", "treated"}:
            raise ValueError(f"Unsupported condition: {condition}")
        if cohort not in COHORT_FACTORS:
            raise ValueError(f"Unsupported cohort: {cohort}")
        sample_counts: dict[str, int] = {}
        for gene_index, (gene, model) in enumerate(BASE_MODELS.items()):
            total, proportions = model[condition]
            # Small deterministic deviations prevent perfectly duplicated samples.
            deviation = ((sample_index + gene_index) % 3) - 1
            adjusted_total = (
                round(total * COHORT_FACTORS[cohort][gene]) + 5 * deviation
            )
            first = round(adjusted_total * proportions[0]) + deviation
            second = adjusted_total - first
            transcripts = transcripts_by_gene[gene]
            sample_counts[transcripts[0]] = max(first, 0)
            sample_counts[transcripts[1]] = max(second, 0)
        counts[sample["sample_id"]] = sample_counts
    return counts


def counts_to_tpm(
    counts: dict[str, dict[str, int]],
) -> dict[str, dict[str, float]]:
    lengths = {transcript: length for transcript, _, length in TRANSCRIPTS}
    result: dict[str, dict[str, float]] = {}
    for sample, sample_counts in counts.items():
        rates = {
            transcript: count / (lengths[transcript] / 1000)
            for transcript, count in sample_counts.items()
        }
        scaling = sum(rates.values()) / 1_000_000
        result[sample] = {
            transcript: rate / scaling for transcript, rate in rates.items()
        }
    return result


def _matvec(matrix: list[list[float]], vector: list[float]) -> list[float]:
    return [
        sum(value * vector[index] for index, value in enumerate(row))
        for row in matrix
    ]


def _dot(left: Iterable[float], right: Iterable[float]) -> float:
    return sum(a * b for a, b in zip(left, right))


def _normalise(vector: list[float]) -> list[float]:
    length = math.sqrt(_dot(vector, vector))
    if length == 0:
        raise ValueError("Cannot normalise a zero vector")
    return [value / length for value in vector]


def _principal_eigenpair(
    matrix: list[list[float]],
    initial: list[float],
    iterations: int = 200,
) -> tuple[float, list[float]]:
    vector = _normalise(initial)
    for _ in range(iterations):
        next_vector = _matvec(matrix, vector)
        if math.sqrt(_dot(next_vector, next_vector)) < 1e-12:
            break
        vector = _normalise(next_vector)
    matrix_vector = _matvec(matrix, vector)
    return _dot(vector, matrix_vector), vector


def pca_coordinates(
    tpm: dict[str, dict[str, float]],
) -> tuple[dict[str, tuple[float, float]], tuple[float, float]]:
    samples = list(tpm)
    transcripts = [entry[0] for entry in TRANSCRIPTS]
    transformed = [
        [math.log2(tpm[sample][transcript] + 1.0) for transcript in transcripts]
        for sample in samples
    ]
    feature_means = [
        sum(row[index] for row in transformed) / len(transformed)
        for index in range(len(transcripts))
    ]
    centred = [
        [value - feature_means[index] for index, value in enumerate(row)]
        for row in transformed
    ]
    denominator = max(len(transcripts) - 1, 1)
    covariance = [
        [
            _dot(centred[row], centred[column]) / denominator
            for column in range(len(samples))
        ]
        for row in range(len(samples))
    ]
    eigenvalue1, vector1 = _principal_eigenpair(
        covariance, [float(index + 1) for index in range(len(samples))]
    )
    deflated = [
        [
            covariance[row][column]
            - eigenvalue1 * vector1[row] * vector1[column]
            for column in range(len(samples))
        ]
        for row in range(len(samples))
    ]
    eigenvalue2, vector2 = _principal_eigenpair(
        deflated, [1.0 if index % 2 == 0 else -1.0 for index in range(len(samples))]
    )
    scale1 = math.sqrt(max(eigenvalue1, 0))
    scale2 = math.sqrt(max(eigenvalue2, 0))
    coordinates = {
        sample: (vector1[index] * scale1, vector2[index] * scale2)
        for index, sample in enumerate(samples)
    }
    total_variance = sum(covariance[index][index] for index in range(len(samples)))
    explained = (
        eigenvalue1 / total_variance if total_variance else 0.0,
        eigenvalue2 / total_variance if total_variance else 0.0,
    )
    return coordinates, explained


def transcript_proportion_effects(
    counts: dict[str, dict[str, int]],
    samples: list[dict[str, str]],
) -> list[dict[str, float | str]]:
    sample_condition = {
        sample["sample_id"]: sample["condition"] for sample in samples
    }
    transcript_to_gene = {
        transcript: gene for transcript, gene, _ in TRANSCRIPTS
    }
    gene_transcripts: dict[str, list[str]] = defaultdict(list)
    for transcript, gene in transcript_to_gene.items():
        gene_transcripts[gene].append(transcript)

    rows: list[dict[str, float | str]] = []
    for gene, transcripts in sorted(gene_transcripts.items()):
        gene_totals = {
            sample: sum(sample_counts[transcript] for transcript in transcripts)
            for sample, sample_counts in counts.items()
        }
        condition_totals = {
            condition: [
                total
                for sample, total in gene_totals.items()
                if sample_condition[sample] == condition
            ]
            for condition in ("control", "treated")
        }
        for transcript in transcripts:
            mean_proportions: dict[str, float] = {}
            for condition in ("control", "treated"):
                proportions = [
                    counts[sample][transcript] / gene_totals[sample]
                    for sample in counts
                    if sample_condition[sample] == condition
                ]
                mean_proportions[condition] = sum(proportions) / len(proportions)
            delta = mean_proportions["treated"] - mean_proportions["control"]
            mean_control_count = sum(condition_totals["control"]) / len(
                condition_totals["control"]
            )
            mean_treated_count = sum(condition_totals["treated"]) / len(
                condition_totals["treated"]
            )
            if abs(delta) >= 0.20:
                interpretation = "large proportion shift"
            elif abs(delta) >= 0.05:
                interpretation = "modest proportion shift"
            else:
                interpretation = "stable proportion"
            rows.append(
                {
                    "gene_id": gene,
                    "transcript_id": transcript,
                    "mean_prop_control": mean_proportions["control"],
                    "mean_prop_treated": mean_proportions["treated"],
                    "delta_transcript_proportion": delta,
                    "mean_gene_count_control": mean_control_count,
                    "mean_gene_count_treated": mean_treated_count,
                    "interpretation": interpretation,
                }
            )
    return rows


def _write_matrix(
    path: Path,
    values: dict[str, dict[str, float | int]],
    number_format: str,
) -> None:
    samples = list(values)
    transcripts = [entry[0] for entry in TRANSCRIPTS]
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["transcript_id", *samples])
        for transcript in transcripts:
            writer.writerow(
                [
                    transcript,
                    *[
                        format(values[sample][transcript], number_format)
                        for sample in samples
                    ],
                ]
            )


def _write_pca(
    path: Path,
    coordinates: dict[str, tuple[float, float]],
    explained: tuple[float, float],
    samples: list[dict[str, str]],
) -> None:
    metadata = {sample["sample_id"]: sample for sample in samples}
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(
            [
                "sample_id",
                "condition",
                "cohort",
                "PC1",
                "PC2",
                "PC1_variance_fraction",
                "PC2_variance_fraction",
            ]
        )
        for sample, (pc1, pc2) in coordinates.items():
            writer.writerow(
                [
                    sample,
                    metadata[sample]["condition"],
                    metadata[sample]["cohort"],
                    f"{pc1:.6f}",
                    f"{pc2:.6f}",
                    f"{explained[0]:.6f}",
                    f"{explained[1]:.6f}",
                ]
            )


def _write_effects(path: Path, rows: list[dict[str, float | str]]) -> None:
    fieldnames = [
        "gene_id",
        "transcript_id",
        "mean_prop_control",
        "mean_prop_treated",
        "delta_transcript_proportion",
        "mean_gene_count_control",
        "mean_gene_count_treated",
        "interpretation",
    ]
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=fieldnames, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        for row in rows:
            formatted = dict(row)
            for field in fieldnames[2:7]:
                formatted[field] = f"{float(row[field]):.6f}"
            writer.writerow(formatted)


def _svg_escape(text: str) -> str:
    return (
        text.replace("&", "&amp;")
        .replace("<", "&lt;")
        .replace(">", "&gt;")
        .replace('"', "&quot;")
    )


def _write_pca_svg(
    path: Path,
    coordinates: dict[str, tuple[float, float]],
    explained: tuple[float, float],
    samples: list[dict[str, str]],
) -> None:
    width, height = 760, 520
    left, right, top, bottom = 90, 30, 55, 75
    xs = [coordinate[0] for coordinate in coordinates.values()]
    ys = [coordinate[1] for coordinate in coordinates.values()]
    x_margin = max((max(xs) - min(xs)) * 0.15, 0.1)
    y_margin = max((max(ys) - min(ys)) * 0.15, 0.1)
    x_min, x_max = min(xs) - x_margin, max(xs) + x_margin
    y_min, y_max = min(ys) - y_margin, max(ys) + y_margin

    def sx(value: float) -> float:
        return left + (value - x_min) / (x_max - x_min) * (width - left - right)

    def sy(value: float) -> float:
        return height - bottom - (value - y_min) / (y_max - y_min) * (
            height - top - bottom
        )

    metadata = {sample["sample_id"]: sample for sample in samples}
    colours = {"control": "#2563eb", "treated": "#dc2626"}
    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">',
        '<rect width="100%" height="100%" fill="#ffffff"/>',
        '<text x="30" y="32" font-family="sans-serif" font-size="22" font-weight="700">Portable transcript-abundance PCA</text>',
        f'<line x1="{left}" y1="{height-bottom}" x2="{width-right}" y2="{height-bottom}" stroke="#334155"/>',
        f'<line x1="{left}" y1="{top}" x2="{left}" y2="{height-bottom}" stroke="#334155"/>',
        f'<text x="{width/2}" y="{height-24}" text-anchor="middle" font-family="sans-serif" font-size="14">PC1 ({explained[0]*100:.1f}% variance)</text>',
        f'<text x="22" y="{height/2}" text-anchor="middle" transform="rotate(-90 22 {height/2})" font-family="sans-serif" font-size="14">PC2 ({explained[1]*100:.1f}% variance)</text>',
    ]
    for sample, (pc1, pc2) in coordinates.items():
        condition = metadata[sample]["condition"]
        x, y = sx(pc1), sy(pc2)
        parts.extend(
            [
                f'<circle cx="{x:.2f}" cy="{y:.2f}" r="8" fill="{colours[condition]}" opacity="0.85"/>',
                f'<text x="{x+11:.2f}" y="{y-9:.2f}" font-family="sans-serif" font-size="12">{_svg_escape(sample)}</text>',
            ]
        )
    parts.extend(
        [
            '<circle cx="585" cy="33" r="6" fill="#2563eb"/>',
            '<text x="597" y="37" font-family="sans-serif" font-size="12">control</text>',
            '<circle cx="665" cy="33" r="6" fill="#dc2626"/>',
            '<text x="677" y="37" font-family="sans-serif" font-size="12">treated</text>',
            f'<text x="{width-30}" y="{height-8}" text-anchor="end" font-family="sans-serif" font-size="10" fill="#64748b">Synthetic concept demo; not Salmon output</text>',
            "</svg>",
        ]
    )
    path.write_text("\n".join(parts) + "\n", encoding="utf-8")


def _write_isoform_svg(
    path: Path,
    effect_rows: list[dict[str, float | str]],
    gene: str = "GENE1",
) -> None:
    rows = [row for row in effect_rows if row["gene_id"] == gene]
    width, height = 760, 520
    chart_top, chart_bottom = 70, 420
    bar_width = 92
    positions = [185, 300, 465, 580]
    colours = {"GENE1_T1": "#0f766e", "GENE1_T2": "#f59e0b"}
    values: list[tuple[str, str, float]] = []
    for condition, field in (
        ("control", "mean_prop_control"),
        ("treated", "mean_prop_treated"),
    ):
        for row in rows:
            values.append(
                (condition, str(row["transcript_id"]), float(row[field]))
            )
    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">',
        '<rect width="100%" height="100%" fill="#ffffff"/>',
        f'<text x="30" y="34" font-family="sans-serif" font-size="22" font-weight="700">{gene} transcript proportions</text>',
        f'<line x1="90" y1="{chart_bottom}" x2="700" y2="{chart_bottom}" stroke="#334155"/>',
        f'<line x1="90" y1="{chart_top}" x2="90" y2="{chart_bottom}" stroke="#334155"/>',
    ]
    for tick in range(6):
        value = tick / 5
        y = chart_bottom - value * (chart_bottom - chart_top)
        parts.extend(
            [
                f'<line x1="85" y1="{y:.1f}" x2="700" y2="{y:.1f}" stroke="#e2e8f0"/>',
                f'<text x="75" y="{y+4:.1f}" text-anchor="end" font-family="sans-serif" font-size="11">{value:.1f}</text>',
            ]
        )
    for position, (condition, transcript, value) in zip(positions, values):
        bar_height = value * (chart_bottom - chart_top)
        y = chart_bottom - bar_height
        parts.extend(
            [
                f'<rect x="{position}" y="{y:.2f}" width="{bar_width}" height="{bar_height:.2f}" fill="{colours[transcript]}" rx="3"/>',
                f'<text x="{position+bar_width/2}" y="{y-8:.2f}" text-anchor="middle" font-family="sans-serif" font-size="12">{value:.2f}</text>',
                f'<text x="{position+bar_width/2}" y="{chart_bottom+20}" text-anchor="middle" font-family="sans-serif" font-size="11">{transcript}</text>',
            ]
        )
    parts.extend(
        [
            '<text x="289" y="478" text-anchor="middle" font-family="sans-serif" font-size="14">control</text>',
            '<text x="569" y="478" text-anchor="middle" font-family="sans-serif" font-size="14">treated</text>',
            '<text x="24" y="255" text-anchor="middle" transform="rotate(-90 24 255)" font-family="sans-serif" font-size="14">Mean transcript proportion</text>',
            f'<text x="{width-30}" y="{height-8}" text-anchor="end" font-family="sans-serif" font-size="10" fill="#64748b">Synthetic effect-size illustration; no inferential p-values</text>',
            "</svg>",
        ]
    )
    path.write_text("\n".join(parts) + "\n", encoding="utf-8")


def _write_loco_design(
    path: Path, samples: list[dict[str, str]]
) -> None:
    cohorts = sorted({sample["cohort"] for sample in samples})
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(
            [
                "held_out_cohort",
                "train_samples",
                "test_samples",
                "preprocessing",
                "baseline",
                "comparison",
                "primary_metrics",
            ]
        )
        for cohort in cohorts:
            train = [
                sample["sample_id"] for sample in samples if sample["cohort"] != cohort
            ]
            test = [
                sample["sample_id"] for sample in samples if sample["cohort"] == cohort
            ]
            writer.writerow(
                [
                    cohort,
                    ",".join(train),
                    ",".join(test),
                    "fit inside training fold only",
                    "elastic-net logistic regression",
                    "small MLP only if justified",
                    "PR-AUC; calibration; MCC",
                ]
            )


def _write_report(
    path: Path,
    explained: tuple[float, float],
    effect_rows: list[dict[str, float | str]],
) -> None:
    gene1_rows = [row for row in effect_rows if row["gene_id"] == "GENE1"]
    deltas = ", ".join(
        f"{row['transcript_id']}: {float(row['delta_transcript_proportion']):+.3f}"
        for row in gene1_rows
    )
    report = f"""# Portable isoform-analysis concept report

## What ran

A deterministic Python-standard-library demonstration generated transcript
counts, length-normalised TPM-like abundance, PCA coordinates, mean transcript
proportions, and leave-one-cohort-out fold definitions.

## Expected positive control

GENE1 has approximately stable gene-level abundance but a designed transcript
proportion switch. Estimated changes are {deltas}. GENE2 instead has higher
gene-level abundance with approximately stable transcript proportions. This
distinguishes a DTU-like pattern from a DGE-like pattern.

PC1 and PC2 explain {explained[0] * 100:.1f}% and {explained[1] * 100:.1f}% of
the variance in the log2(TPM + 1) toy matrix.

## What this does not establish

- No reads were pseudoaligned by this script.
- No inferential DTU model or p-value was calculated.
- No annotation uncertainty, inferential replicate uncertainty, or batch
  correction was modelled.
- The tiny balanced design is educational and cannot justify biological or
  therapeutic claims.

Use the Snakemake and R tracks for actual FastQC, Salmon, tximport, DRIMSeq, and
stageR evidence.
"""
    path.write_text(report, encoding="utf-8")


def run_demo(sample_sheet: Path, output_dir: Path) -> dict[str, Path]:
    output_dir.mkdir(parents=True, exist_ok=True)
    samples = read_samples(sample_sheet)
    counts = generate_counts(samples)
    tpm = counts_to_tpm(counts)
    coordinates, explained = pca_coordinates(tpm)
    effect_rows = transcript_proportion_effects(counts, samples)

    outputs = {
        "counts": output_dir / "transcript_counts.tsv",
        "tpm": output_dir / "transcript_tpm.tsv",
        "pca": output_dir / "pca_coordinates.tsv",
        "effects": output_dir / "dtu_effect_sizes.tsv",
        "pca_svg": output_dir / "pca.svg",
        "isoform_svg": output_dir / "GENE1_isoform_proportions.svg",
        "loco": output_dir / "leave_one_cohort_out_folds.tsv",
        "report": output_dir / "report.md",
    }
    _write_matrix(outputs["counts"], counts, "d")
    _write_matrix(outputs["tpm"], tpm, ".6f")
    _write_pca(outputs["pca"], coordinates, explained, samples)
    _write_effects(outputs["effects"], effect_rows)
    _write_pca_svg(outputs["pca_svg"], coordinates, explained, samples)
    _write_isoform_svg(outputs["isoform_svg"], effect_rows)
    _write_loco_design(outputs["loco"], samples)
    _write_report(outputs["report"], explained, effect_rows)
    return outputs
