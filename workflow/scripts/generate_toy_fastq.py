#!/usr/bin/env python3
"""Generate deterministic paired-end teaching reads for one configured sample.

The reads are synthetic and intentionally tiny. They exercise workflow wiring;
they are not suitable for benchmarking quantification accuracy.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import random
from pathlib import Path


def parse_fasta(path: Path) -> dict[str, str]:
    records: dict[str, list[str]] = {}
    name: str | None = None
    with path.open(encoding="utf-8") as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                name = line[1:].split()[0]
                records[name] = []
            elif name is None:
                raise ValueError("FASTA sequence encountered before a header")
            else:
                records[name].append(line.upper())
    return {key: "".join(parts) for key, parts in records.items()}


def read_sample(path: Path, sample_id: str) -> dict[str, str]:
    with path.open(encoding="utf-8", newline="") as handle:
        rows = [row for row in csv.DictReader(handle, delimiter="\t")]
    matches = [row for row in rows if row["sample_id"] == sample_id]
    if len(matches) != 1:
        raise ValueError(
            f"Expected exactly one metadata row for {sample_id!r}, found {len(matches)}"
        )
    return matches[0]


def reverse_complement(sequence: str) -> str:
    return sequence.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]


def transcript_weights(condition: str) -> dict[str, int]:
    if condition not in {"control", "treated"}:
        raise ValueError(f"Unsupported condition: {condition}")

    gene1 = (
        {"GENE1_T1": 28, "GENE1_T2": 7}
        if condition == "control"
        else {"GENE1_T1": 10, "GENE1_T2": 25}
    )
    gene2_scale = 2 if condition == "treated" else 1
    return {
        **gene1,
        "GENE2_T1": 12 * gene2_scale,
        "GENE2_T2": 8 * gene2_scale,
        "GENE3_T1": 10,
        "GENE3_T2": 8,
        "GENE4_T1": 7,
        "GENE4_T2": 9,
    }


def write_fastq_pair(
    transcripts: dict[str, str],
    weights: dict[str, int],
    r1_path: Path,
    r2_path: Path,
    seed: int,
) -> int:
    rng = random.Random(seed)
    population = [
        transcript
        for transcript, weight in weights.items()
        for _ in range(weight)
    ]
    read_length = 50
    fragment_length = 120
    number_of_pairs = 160

    r1_path.parent.mkdir(parents=True, exist_ok=True)
    r2_path.parent.mkdir(parents=True, exist_ok=True)

    with r1_path.open("w", encoding="utf-8") as r1_handle, r2_path.open(
        "w", encoding="utf-8"
    ) as r2_handle:
        for index in range(number_of_pairs):
            transcript_id = rng.choice(population)
            sequence = transcripts[transcript_id]
            if len(sequence) < fragment_length:
                raise ValueError(
                    f"{transcript_id} is shorter than the {fragment_length}-nt fragment"
                )
            start = rng.randint(0, len(sequence) - fragment_length)
            fragment = sequence[start : start + fragment_length]
            read1 = fragment[:read_length]
            read2 = reverse_complement(fragment[-read_length:])
            quality = "I" * read_length
            name = f"toy_{index:04d}_{transcript_id}"
            r1_handle.write(f"@{name}/1\n{read1}\n+\n{quality}\n")
            r2_handle.write(f"@{name}/2\n{read2}\n+\n{quality}\n")
    return number_of_pairs


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser()
    parser.add_argument("--sample", required=True)
    parser.add_argument("--samples", type=Path, required=True)
    parser.add_argument("--reference", type=Path, required=True)
    parser.add_argument("--r1", type=Path, required=True)
    parser.add_argument("--r2", type=Path, required=True)
    return parser


def main() -> None:
    args = build_parser().parse_args()
    metadata = read_sample(args.samples, args.sample)
    transcripts = parse_fasta(args.reference)
    weights = transcript_weights(metadata["condition"])
    missing = sorted(set(weights) - set(transcripts))
    if missing:
        raise ValueError(f"Reference is missing transcripts: {', '.join(missing)}")

    seed = int(hashlib.sha256(args.sample.encode("utf-8")).hexdigest()[:8], 16)
    count = write_fastq_pair(transcripts, weights, args.r1, args.r2, seed)
    print(
        f"Generated {count} synthetic read pairs for {args.sample} "
        f"({metadata['condition']}, {metadata['cohort']})."
    )


if __name__ == "__main__":
    main()
