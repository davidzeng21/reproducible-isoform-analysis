#!/usr/bin/env python3
"""Combine Salmon quant.sf files into transcript-by-sample matrices."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path


def sample_ids(path: Path) -> list[str]:
    with path.open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    identifiers = [row["sample_id"] for row in rows]
    if not identifiers or len(identifiers) != len(set(identifiers)):
        raise ValueError("Sample identifiers must be non-empty and unique")
    return identifiers


def read_quant(path: Path) -> dict[str, tuple[float, float]]:
    with path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"Name", "TPM", "NumReads"}
        if reader.fieldnames is None or not required.issubset(reader.fieldnames):
            raise ValueError(f"{path} does not look like a Salmon quant.sf")
        return {
            row["Name"]: (float(row["NumReads"]), float(row["TPM"]))
            for row in reader
        }


def write_matrix(
    destination: Path,
    transcripts: list[str],
    samples: list[str],
    quants: dict[str, dict[str, tuple[float, float]]],
    value_index: int,
) -> None:
    destination.parent.mkdir(parents=True, exist_ok=True)
    with destination.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["transcript_id", *samples])
        for transcript in transcripts:
            writer.writerow(
                [
                    transcript,
                    *[
                        f"{quants[sample][transcript][value_index]:.6f}"
                        for sample in samples
                    ],
                ]
            )


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser()
    parser.add_argument("--samples", type=Path, required=True)
    parser.add_argument("--salmon-root", type=Path, required=True)
    parser.add_argument("--counts", type=Path, required=True)
    parser.add_argument("--tpm", type=Path, required=True)
    return parser


def main() -> None:
    args = build_parser().parse_args()
    samples = sample_ids(args.samples)
    quants = {
        sample: read_quant(args.salmon_root / sample / "quant.sf")
        for sample in samples
    }
    transcript_sets = [set(quant) for quant in quants.values()]
    if any(current != transcript_sets[0] for current in transcript_sets[1:]):
        raise ValueError("Salmon files contain different transcript identifiers")
    transcripts = sorted(transcript_sets[0])
    write_matrix(args.counts, transcripts, samples, quants, value_index=0)
    write_matrix(args.tpm, transcripts, samples, quants, value_index=1)
    print(f"Wrote {len(transcripts)} transcripts across {len(samples)} samples.")


if __name__ == "__main__":
    main()
