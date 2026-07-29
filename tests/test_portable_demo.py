from __future__ import annotations

import csv
import tempfile
import unittest
from pathlib import Path

from analysis.python.portable_demo import (
    counts_to_tpm,
    generate_counts,
    pca_coordinates,
    read_samples,
    run_demo,
    transcript_proportion_effects,
)


ROOT = Path(__file__).resolve().parents[1]
SAMPLE_SHEET = ROOT / "config" / "samples.tsv"


class PortableDemoTests(unittest.TestCase):
    def setUp(self) -> None:
        self.samples = read_samples(SAMPLE_SHEET)
        self.counts = generate_counts(self.samples)

    def test_gene1_is_dtu_like_positive_control(self) -> None:
        rows = transcript_proportion_effects(self.counts, self.samples)
        gene1 = [row for row in rows if row["gene_id"] == "GENE1"]
        self.assertEqual(len(gene1), 2)
        deltas = {
            str(row["transcript_id"]): float(row["delta_transcript_proportion"])
            for row in gene1
        }
        self.assertLess(deltas["GENE1_T1"], -0.45)
        self.assertGreater(deltas["GENE1_T2"], 0.45)

        control_gene_counts = [
            row["mean_gene_count_control"] for row in gene1
        ]
        treated_gene_counts = [
            row["mean_gene_count_treated"] for row in gene1
        ]
        self.assertAlmostEqual(
            float(control_gene_counts[0]),
            float(treated_gene_counts[0]),
            delta=80,
        )

    def test_gene2_is_dge_like_negative_dtu_control(self) -> None:
        rows = transcript_proportion_effects(self.counts, self.samples)
        gene2 = [row for row in rows if row["gene_id"] == "GENE2"]
        for row in gene2:
            self.assertLess(abs(float(row["delta_transcript_proportion"])), 0.03)
            self.assertGreater(
                float(row["mean_gene_count_treated"]),
                1.8 * float(row["mean_gene_count_control"]),
            )

    def test_tpm_sums_to_one_million_per_sample(self) -> None:
        tpm = counts_to_tpm(self.counts)
        for sample_values in tpm.values():
            self.assertAlmostEqual(sum(sample_values.values()), 1_000_000, places=5)

    def test_pca_returns_finite_two_dimensional_coordinates(self) -> None:
        tpm = counts_to_tpm(self.counts)
        coordinates, explained = pca_coordinates(tpm)
        self.assertEqual(set(coordinates), {sample["sample_id"] for sample in self.samples})
        self.assertEqual(len(explained), 2)
        self.assertGreater(explained[0], 0)
        self.assertGreaterEqual(explained[1], 0)

    def test_run_demo_writes_parseable_outputs(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            outputs = run_demo(SAMPLE_SHEET, Path(temporary))
            self.assertTrue(all(path.is_file() for path in outputs.values()))
            with outputs["effects"].open(encoding="utf-8", newline="") as handle:
                rows = list(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual(len(rows), 8)
            self.assertIn("delta_transcript_proportion", rows[0])


if __name__ == "__main__":
    unittest.main()
