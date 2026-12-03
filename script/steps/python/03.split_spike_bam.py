#!/usr/bin/env python3
"""Route proper read pairs from a joint spike-in chunk to named BAMs."""

from __future__ import annotations

import argparse
from collections import Counter
from contextlib import ExitStack
from itertools import groupby
from pathlib import Path

import pysam


def passes_quality(read: pysam.AlignedSegment, args: argparse.Namespace) -> bool:
    if (
        not read.is_paired
        or not read.is_proper_pair
        or read.is_unmapped
        or read.mate_is_unmapped
        or read.is_qcfail
        or read.is_duplicate
        or read.mapping_quality < args.min_mapq
        or not read.query_length
    ):
        return False
    aligned_bases = sum(
        length for operation, length in read.cigartuples if operation in (0, 7, 8)
    )
    return aligned_bases >= max(
        args.min_aligned_bases, args.min_aligned_fraction * read.query_length
    )


def split_bams(args: argparse.Namespace) -> None:
    # Pysam counts one caller thread per handle. Share one main thread
    # across the handles and distribute the remaining CPUs to BGZF workers.
    extra_workers = args.threads - 1
    input_workers = extra_workers // (len(args.target) + 1)
    output_workers, remainder = divmod(
        extra_workers - input_workers, len(args.target)
    )
    with ExitStack() as stack:
        bam = stack.enter_context(
            pysam.AlignmentFile(str(args.input), "rb", threads=1 + input_workers)
        )
        if bam.header.get("HD", {}).get("SO") == "coordinate":
            raise ValueError(f"Expected read pairs grouped by name: {args.input}")
        target_ids = {}
        names = set()
        for name, fasta, contigs in args.target:
            if Path(name).name != name or name in {".", ".."} or name in names:
                raise ValueError(f"Invalid or repeated spike-in name: {name}")
            names.add(name)
            with pysam.FastaFile(fasta) as reference:
                chromosomes = (
                    [contig.strip() for contig in contigs.split(",")]
                    if contigs else reference.references
                )
                for contig in chromosomes:
                    index = bam.get_tid(contig)
                    if (
                        index < 0 or contig not in reference.references
                        or bam.lengths[index] != reference.get_reference_length(contig)
                    ):
                        raise ValueError(
                            f"Spike-in contig missing or mismatched: {name}/{contig}"
                        )
                    if index in target_ids:
                        raise ValueError(f"Spike-in contig assigned twice: {contig}")
                    target_ids[index] = name

        outputs = {
            name: stack.enter_context(
                pysam.AlignmentFile(
                    str(args.output_dir / f"{name}.bam"), "wb", template=bam,
                    threads=1 + output_workers + (position < remainder),
                )
            )
            for position, (name, _, _) in enumerate(args.target)
        }
        count: Counter[str] = Counter()
        seen = 0
        # BWA and BISCUIT write the alignments of each input pair together.
        for _, reads in groupby(bam, key=lambda read: read.query_name):
            seen += 1
            primary = [
                read for read in reads
                if not read.is_secondary and not read.is_supplementary
            ]
            if len(primary) != 2:
                continue
            first_read, second_read = primary
            target = target_ids.get(first_read.reference_id)
            if (
                target is None
                or first_read.reference_id != second_read.reference_id
                or first_read.is_read1 == second_read.is_read1
                or first_read.is_read2 == second_read.is_read2
                or not all(passes_quality(read, args) for read in primary)
            ):
                continue
            for read in primary:
                outputs[target].write(read)
            count[target] += 1

    print(f"[dbitm] spike-in pairs examined: {seen}")
    for name in outputs:
        print(f"[dbitm] spike-in pairs assigned to {name}: {count[name]}")
    print(f"[dbitm] spike-in pairs unassigned: {seen - sum(count.values())}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument(
        "--target", nargs=3, action="append", required=True,
        metavar=("NAME", "FASTA", "CHROMOSOMES"),
        help="Target name, calling FASTA and comma-separated contigs (empty: all)",
    )
    parser.add_argument("--min-mapq", type=int, required=True)
    parser.add_argument("--min-aligned-bases", type=int, required=True)
    parser.add_argument("--min-aligned-fraction", type=float, required=True)
    parser.add_argument(
        "--threads", type=int, default=1,
        help="CPU budget for BAM compression and decompression",
    )
    args = parser.parse_args()
    if args.threads < 1:
        parser.error("--threads must be at least 1")
    if not 0 <= args.min_mapq <= 60:
        parser.error("--min-mapq must be in [0, 60]")
    if args.min_aligned_bases < 0:
        parser.error("--min-aligned-bases must be non-negative")
    if not 0 <= args.min_aligned_fraction <= 1:
        parser.error("--min-aligned-fraction must be in [0, 1]")
    try:
        split_bams(args)
    except (OSError, ValueError) as error:
        parser.exit(1, f"[dbitm] spike-in split: {error}\n")


if __name__ == "__main__":
    main()
