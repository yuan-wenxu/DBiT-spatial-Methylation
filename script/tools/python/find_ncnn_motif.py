#!/usr/bin/env python3
"""Count C and T at the NCNN site in FASTQ reads."""

from __future__ import annotations

import argparse
import gzip
from collections import Counter
from pathlib import Path

from find_r1_5hmc_motif import fastq_reads


REFERENCE_PATH = Path(__file__).resolve().parents[3] / "docs" / "NCNN.tsv"
BASES = frozenset("ACGT")
COMPLEMENT = str.maketrans("ACGT", "TGCA")
MIDDLE_LENGTH = 4


class Motif:
    def __init__(
        self,
        left: str,
        right: str,
        target_offset: int,
        calls: dict[str, str],
        mismatch_percent: int,
    ) -> None:
        self.left = left
        self.right = right
        self.target = len(left) + target_offset
        self.right_start = len(left) + MIDDLE_LENGTH
        self.length = self.right_start + len(right)
        self.variable_sites = tuple(
            index for index in range(len(left), self.right_start)
            if index != self.target
        )
        self.calls = calls
        flank_length = len(left) + len(right)
        self.max_mismatches = flank_length * mismatch_percent // 100
        seed_count = self.max_mismatches + 1
        self.seeds: list[tuple[int, str]] = []
        if seed_count <= flank_length:
            left_seed_count = seed_count * len(left) // flank_length
            flanks = (
                (0, left, left_seed_count),
                (self.right_start, right, seed_count - left_seed_count),
            )
            for offset, flank, blocks in flanks:
                for block in range(blocks):
                    start = block * len(flank) // blocks
                    end = (block + 1) * len(flank) // blocks
                    self.seeds.append((offset + start, flank[start:end]))

    def find_calls(self, sequence: str) -> set[str]:
        last_start = len(sequence) - self.length
        if last_start < 0:
            return set()

        # With k substitutions, at least one of k+1 disjoint seeds is exact.
        starts = set()
        for offset, seed in self.seeds:
            end = last_start + offset + len(seed)
            position = sequence.find(seed, offset, end)
            while position != -1:
                starts.add(position - offset)
                position = sequence.find(seed, position + 1, end)

        calls = set()
        candidates = starts if self.seeds else range(last_start + 1)
        for start in candidates:
            call = self.calls.get(sequence[start + self.target])
            if call is None or any(
                sequence[start + index] not in BASES
                for index in self.variable_sites
            ):
                continue
            left_read = sequence[start : start + len(self.left)]
            right_read = sequence[
                start + self.right_start : start + self.length
            ]
            mismatches = sum(a != b for a, b in zip(left_read, self.left))
            if mismatches > self.max_mismatches:
                continue
            mismatches += sum(a != b for a, b in zip(right_read, self.right))
            if mismatches <= self.max_mismatches:
                calls.add(call)
        return calls


def load_motifs(mismatch_percent: int) -> tuple[Motif, Motif]:
    reference = REFERENCE_PATH.read_text(encoding="ascii").strip().upper()
    left, _, right = reference.partition("NCNN")
    if not left or not right or (set(left + right) - BASES):
        raise ValueError(
            f"expected A/C/G/T flanks around NCNN in {REFERENCE_PATH}"
        )
    return (
        Motif(left, right, 1, {"C": "C", "T": "T"}, mismatch_percent),
        Motif(
            right.translate(COMPLEMENT)[::-1],
            left.translate(COMPLEMENT)[::-1],
            2,
            {"G": "C", "A": "T"},
            mismatch_percent,
        ),
    )


def count_fastq(path: Path, motifs: tuple[Motif, Motif]) -> Counter[str]:
    counts: Counter[str] = Counter()
    opener = gzip.open if path.suffix == ".gz" else open
    forward, reverse = motifs
    with opener(path, "rt", encoding="ascii") as handle:
        for _, sequence in fastq_reads(handle):
            counts["total_reads"] += 1
            sequence = sequence.upper()
            calls = forward.find_calls(sequence) | reverse.find_calls(sequence)
            if len(calls) == 1:
                counts[calls.pop()] += 1
            elif calls:
                counts["ambiguous_reads"] += 1
    return counts


def print_counts(label: str, counts: Counter[str]) -> None:
    called = counts["C"] + counts["T"]
    fraction = f"{counts['C'] / called:.6f}" if called else "NA"
    print(
        label, counts["total_reads"], called + counts["ambiguous_reads"],
        counts["C"], counts["T"], counts["ambiguous_reads"], fraction, sep="\t",
    )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fastq", nargs="+", type=Path, help="FASTQ or FASTQ.gz")
    parser.add_argument(
        "--mismatch-percent",
        type=int,
        default=10,
        help="Mismatch percentage across both flanks, rounded down [10]",
    )
    args = parser.parse_args()
    if not 0 <= args.mismatch_percent <= 100:
        parser.error("--mismatch-percent must be between 0 and 100")
    try:
        motifs = load_motifs(args.mismatch_percent)
    except (OSError, ValueError) as exc:
        parser.error(str(exc))

    print("file\ttotal_reads\tmatched_reads\tC\tT\tambiguous_reads\tC_fraction")
    totals: Counter[str] = Counter()
    for path in args.fastq:
        try:
            counts = count_fastq(path, motifs)
        except (OSError, EOFError, ValueError) as exc:
            parser.error(f"{path}: {exc}")
        totals.update(counts)
        print_counts(str(path), counts)
    if len(args.fastq) > 1:
        print_counts("TOTAL", totals)


if __name__ == "__main__":
    main()
