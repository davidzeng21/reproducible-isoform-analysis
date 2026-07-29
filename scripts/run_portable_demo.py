#!/usr/bin/env python3
"""Run or clean the deterministic portable concept demonstration."""

from __future__ import annotations

import argparse
import shutil
import sys
from pathlib import Path

REPOSITORY_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_OUTPUT = REPOSITORY_ROOT / "results" / "portable_demo"

if str(REPOSITORY_ROOT) not in sys.path:
    sys.path.insert(0, str(REPOSITORY_ROOT))

from analysis.python.portable_demo import run_demo


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--samples",
        type=Path,
        default=REPOSITORY_ROOT / "config" / "samples.tsv",
    )
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument(
        "--clean",
        action="store_true",
        help="Remove the portable-demo output directory and exit.",
    )
    return parser


def main() -> None:
    args = build_parser().parse_args()
    if args.clean:
        if args.output_dir.exists():
            shutil.rmtree(args.output_dir)
            print(f"Removed {args.output_dir}")
        else:
            print(f"Nothing to remove: {args.output_dir}")
        return

    outputs = run_demo(args.samples, args.output_dir)
    print("Portable concept demo completed:")
    for label, path in outputs.items():
        print(f"  {label:12s} {path.relative_to(REPOSITORY_ROOT)}")


if __name__ == "__main__":
    main()
