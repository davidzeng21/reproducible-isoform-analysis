from __future__ import annotations

import csv
import tempfile
import unittest
from pathlib import Path

from workflow.scripts.build_salmon_matrices import (
    read_quant,
    sample_ids,
    write_matrix,
)
from workflow.scripts.generate_toy_fastq import (
    parse_fasta,
    read_sample,
    reverse_complement,
    transcript_weights,
    write_fastq_pair,
)


ROOT = Path(__file__).resolve().parents[1]


class ToyFastqTests(unittest.TestCase):
    def test_reference_and_metadata_are_compatible(self) -> None:
        transcripts = parse_fasta(ROOT / "data" / "reference" / "transcripts.fa")
        metadata = read_sample(ROOT / "config" / "samples.tsv", "A_control")
        weights = transcript_weights(metadata["condition"])
        self.assertEqual(set(transcripts), set(weights))

    def test_fastq_pair_is_deterministic_and_well_formed(self) -> None:
        transcripts = parse_fasta(ROOT / "data" / "reference" / "transcripts.fa")
        weights = transcript_weights("treated")
        with tempfile.TemporaryDirectory() as temporary:
            r1 = Path(temporary) / "R1.fastq"
            r2 = Path(temporary) / "R2.fastq"
            count = write_fastq_pair(transcripts, weights, r1, r2, seed=42)
            self.assertEqual(count, 160)
            r1_lines = r1.read_text(encoding="utf-8").splitlines()
            r2_lines = r2.read_text(encoding="utf-8").splitlines()
            self.assertEqual(len(r1_lines), 4 * count)
            self.assertEqual(len(r2_lines), 4 * count)
            self.assertTrue(all(len(r1_lines[index]) == 50 for index in range(1, len(r1_lines), 4)))
            self.assertTrue(all(len(r2_lines[index]) == 50 for index in range(1, len(r2_lines), 4)))

    def test_reverse_complement(self) -> None:
        self.assertEqual(reverse_complement("ACGTN"), "NACGT")


class SalmonMatrixTests(unittest.TestCase):
    def test_quant_reader_and_matrix_writer(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            sample_sheet = root / "samples.tsv"
            sample_sheet.write_text(
                "sample_id\tcondition\tcohort\treplicate\n"
                "s1\tcontrol\tA\t1\n"
                "s2\ttreated\tB\t1\n",
                encoding="utf-8",
            )
            samples = sample_ids(sample_sheet)
            self.assertEqual(samples, ["s1", "s2"])

            quants = {}
            for sample, offset in (("s1", 0), ("s2", 1)):
                path = root / sample / "quant.sf"
                path.parent.mkdir()
                path.write_text(
                    "Name\tLength\tEffectiveLength\tTPM\tNumReads\n"
                    f"tx1\t100\t80\t{600000 + offset}.0\t{60 + offset}.0\n"
                    f"tx2\t120\t100\t{400000 - offset}.0\t{40 - offset}.0\n",
                    encoding="utf-8",
                )
                quants[sample] = read_quant(path)
            output = root / "counts.tsv"
            write_matrix(output, ["tx1", "tx2"], samples, quants, value_index=0)
            with output.open(encoding="utf-8", newline="") as handle:
                rows = list(csv.reader(handle, delimiter="\t"))
            self.assertEqual(rows[0], ["transcript_id", "s1", "s2"])
            self.assertEqual(rows[1], ["tx1", "60.000000", "61.000000"])


if __name__ == "__main__":
    unittest.main()
