#!/usr/bin/env python3
"""Generate read-cycle M-bias QC from a pooled methylation BAM."""

from __future__ import annotations

import argparse
import csv
import math
import multiprocessing
import os
import random
import sys
from collections import defaultdict
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path
from typing import DefaultDict, Iterator, List, Optional, Set, Tuple

import matplotlib
import pysam

matplotlib.use("Agg")
import matplotlib.pyplot as plt


PAIRED_FLAGS = {83, 99, 147, 163}

# key: (read, cycle from 5' end), value: [methylated, unmethylated]
MbiasCounts = DefaultDict[Tuple[str, int], list[int]]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Calculate aggregate CG M-bias for TAPS/TAPS-v2, EM-seq, "
            "Cabernet, or SmC from a pooled coordinate-sorted BAM."
        )
    )
    parser.add_argument(
        "--assay",
        choices=("taps", "taps-v2", "emseq", "cabernet", "smc", "smch"),
        required=True,
    )
    parser.add_argument("--bam", required=True, help="Input pooled BAM.")
    parser.add_argument(
        "--use-yd", action="store_true",
        help="Use BISCUIT YD tags to select conversion strands.",
    )
    parser.add_argument("--reference", required=True, help="Reference FASTA with .fai index.")
    parser.add_argument(
        "--chromosomes",
        default="",
        help=(
            "Optional comma-separated contigs to include; alignments on any "
            "other contig are ignored. Default: all contigs."
        ),
    )
    parser.add_argument("--label", required=True, help="Output label, for example host or lambda or puc19.")
    parser.add_argument("--output-dir", required=True, help="Directory for TSV and PNG outputs.")
    parser.add_argument(
        "--subsample-fraction",
        type=float,
        default=0.1,
        help="Deterministic record sampling fraction in (0, 1]. Default: 0.1.",
    )
    parser.add_argument(
        "--max-records",
        type=int,
        default=10_000_000,
        help="Maximum selected alignment records; 0 means unlimited. Default: 10,000,000.",
    )
    parser.add_argument("--seed", type=int, default=42, help="Sampling seed. Default: 42.")
    parser.add_argument(
        "--jobs", type=int, default=1,
        help="Worker processes for sampled read batches. Default: 1.",
    )
    parser.add_argument(
        "--batch-size", type=int, default=10_000,
        help="Selected alignment records per worker batch. Default: 10000.",
    )
    parser.add_argument(
        "--max-cycle", type=int, default=150, help="Maximum cycle to report. Default: 150."
    )
    parser.add_argument(
        "--min-cycle-coverage",
        type=int,
        default=500,
        help=(
            "Skip cycles whose total CpG coverage does not exceed this value "
            "from the TSV and PNG outputs. Default: 500."
        ),
    )
    parser.add_argument(
        "--r1-original-length",
        type=int,
        default=150,
        help=(
            "Original barcode-bearing read length before trimming; cycles for "
            "--right-aligned-read are shifted back to these original read "
            "coordinates. Default: 150."
        ),
    )
    parser.add_argument(
        "--right-aligned-read",
        choices=("R1", "R2", "none"),
        default="R1",
        help=(
            "Read whose trimmed sequence is the rightmost suffix of the "
            "original read. Default: R1."
        ),
    )
    parser.add_argument(
        "--min-base-quality",
        type=int,
        default=30,
        help="Minimum quality for bases used in a call. Default: 30.",
    )
    parser.add_argument(
        "--min-mapping-quality",
        type=int,
        default=10,
        help="Minimum read mapping quality. Default: 10.",
    )
    parser.add_argument(
        "--dry-run", action="store_true", help="Validate and print resolved inputs only."
    )
    return parser.parse_args()


def validate_args(args: argparse.Namespace) -> None:
    if not 0 < args.subsample_fraction <= 1:
        raise ValueError("subsample-fraction must be in (0, 1]")
    if args.max_records < 0:
        raise ValueError("max-records must be >= 0")
    if args.jobs < 1:
        raise ValueError("jobs must be >= 1")
    if args.batch_size < 1:
        raise ValueError("batch-size must be >= 1")
    if args.max_cycle <= 0:
        raise ValueError("max-cycle must be > 0")
    if args.min_cycle_coverage < 0:
        raise ValueError("min-cycle-coverage must be >= 0")
    if args.r1_original_length < 0:
        raise ValueError("r1-original-length must be >= 0")
    if args.min_base_quality < 0:
        raise ValueError("min-base-quality must be >= 0")
    if args.min_mapping_quality < 0:
        raise ValueError("min-mapping-quality must be >= 0")
    if not args.label or any(char in args.label for char in "/\\"):
        raise ValueError("label must be a non-empty filename component")

    bam_path = Path(args.bam)
    reference_path = Path(args.reference)
    if not bam_path.is_file():
        raise FileNotFoundError(f"input BAM not found: {bam_path}")
    if not reference_path.is_file():
        raise FileNotFoundError(f"reference FASTA not found: {reference_path}")
    validate_chromosome_selection(args, parse_selected_chromosomes(args.chromosomes))


def parse_selected_chromosomes(raw: str) -> List[str]:
    selected: List[str] = []
    seen: Set[str] = set()
    for name in raw.split(","):
        name = name.strip()
        if not name or name in seen:
            continue
        seen.add(name)
        selected.append(name)
    return selected


def validate_chromosome_selection(
    args: argparse.Namespace, selected: List[str]
) -> None:
    if not selected:
        return
    try:
        with pysam.AlignmentFile(args.bam, "rb") as bam_file:
            bam_references = set(bam_file.references)
        with pysam.FastaFile(args.reference) as fasta:
            fasta_references = set(fasta.references)
    except (OSError, ValueError) as error:
        raise ValueError(f"cannot inspect BAM/FASTA for --chromosomes: {error}")
    missing_bam = [name for name in selected if name not in bam_references]
    missing_fasta = [name for name in selected if name not in fasta_references]
    problems: List[str] = []
    if missing_bam:
        problems.append(f"absent from BAM header: {','.join(missing_bam)}")
    if missing_fasta:
        problems.append(f"absent from FASTA index: {','.join(missing_fasta)}")
    if problems:
        raise ValueError("--chromosomes selection invalid (" + "; ".join(problems) + ")")


def base_quality_passes(
    qualities: Optional[list[int]], query_positions: Tuple[int, ...], minimum: int
) -> bool:
    if minimum == 0:
        return True
    if qualities is None:
        return False
    return all(qualities[position] >= minimum for position in query_positions)


def has_unclear_conversion_strand(record: pysam.AlignedSegment) -> bool:
    """Return whether BISCUIT marked the conversion strand as unknown."""
    try:
        return record.get_tag("YD") == "u"
    except KeyError:
        return False


def classify_taps(
    record: pysam.AlignedSegment,
    query_pos: int,
    ref_pos: int,
    reference_sequence: str,
    min_base_quality: int,
) -> Optional[Tuple[bool, int]]:
    """Return TAPS methylation status and caller-aligned query position."""
    sequence = record.query_sequence
    if not sequence or query_pos + 1 >= len(sequence):
        return None
    if ref_pos < 0 or ref_pos + 1 >= len(reference_sequence):
        return None
    if reference_sequence[ref_pos : ref_pos + 2] != "CG":
        return None
    if not base_quality_passes(
        record.query_qualities, (query_pos, query_pos + 1), min_base_quality
    ):
        return None

    dinucleotide = sequence[query_pos : query_pos + 2].upper()
    if dinucleotide in {"TG", "CA"}:
        return True, query_pos
    if dinucleotide == "CG":
        return False, query_pos
    return None


def classify_emseq(
    record: pysam.AlignedSegment,
    query_pos: int,
    ref_pos: int,
    reference_sequence: str,
    min_base_quality: int,
    conversion_strand: str = "",
) -> Optional[Tuple[bool, int]]:
    """Return EM-seq methylation status and caller-aligned query position."""
    sequence = record.query_sequence
    if not sequence or query_pos + 1 >= len(sequence):
        return None
    if ref_pos < 0 or ref_pos + 1 >= len(reference_sequence):
        return None
    if reference_sequence[ref_pos : ref_pos + 2] != "CG":
        return None
    if not base_quality_passes(
        record.query_qualities, (query_pos, query_pos + 1), min_base_quality
    ):
        return None

    dinucleotide = sequence[query_pos : query_pos + 2].upper()
    if (
        (dinucleotide == "TG" and conversion_strand != "r")
        or (dinucleotide == "CA" and conversion_strand != "f")
    ):
        return False, query_pos
    if dinucleotide == "CG":
        return True, query_pos
    return None


def add_observation(
    counts: MbiasCounts,
    record: pysam.AlignedSegment,
    query_pos: int,
    read_length: int,
    methylated: bool,
    max_cycle: int,
    r1_original_length: int,
    right_aligned_read: str,
) -> None:
    read_label = "R1" if record.is_read1 else "R2"
    cycle_offset = 0
    if read_label == right_aligned_read and r1_original_length:
        if read_length > r1_original_length:
            raise ValueError(
                f"trimmed {read_label} length exceeds configured original "
                "read length: "
                f"{read_length} > {r1_original_length}"
            )
        cycle_offset = r1_original_length - read_length
    if record.is_reverse:
        cycle_from_5p = cycle_offset + read_length - query_pos
    else:
        cycle_from_5p = cycle_offset + query_pos + 1

    value_index = 0 if methylated else 1
    if 1 <= cycle_from_5p <= max_cycle:
        counts[(read_label, cycle_from_5p)][value_index] += 1


@dataclass
class SamplingStats:
    records_scanned: int = 0
    records_selected: int = 0


def selected_records(
    args: argparse.Namespace,
    bam_file: pysam.AlignmentFile,
    selected_chromosomes: List[str],
    stats: SamplingStats,
) -> Iterator[pysam.AlignedSegment]:
    """Keep sampling order and the record cap independent of worker count."""
    rng = random.Random(args.seed)
    if selected_chromosomes:
        record_iterator = (
            record
            for chromosome in selected_chromosomes
            for record in bam_file.fetch(chromosome)
        )
    else:
        record_iterator = bam_file.fetch(until_eof=True)
    for record in record_iterator:
        stats.records_scanned += 1
        if record.is_unmapped or record.is_secondary or record.is_supplementary:
            continue
        if args.use_yd and not record.is_paired:
            raise ValueError(
                "paired-end M-bias requires paired alignments; "
                "rerun spike-align and pool"
            )
        if record.flag not in PAIRED_FLAGS:
            continue
        if args.use_yd:
            if not record.has_tag("YD") or record.get_tag("YD") not in {"f", "r"}:
                continue
        elif has_unclear_conversion_strand(record):
            continue
        if record.mapping_quality < args.min_mapping_quality:
            continue
        if args.subsample_fraction < 1 and rng.random() >= args.subsample_fraction:
            continue
        if args.max_records and stats.records_selected >= args.max_records:
            break
        if not record.query_sequence or record.reference_name is None:
            continue
        stats.records_selected += 1
        yield record


def count_record_observations(
    args: argparse.Namespace,
    record: pysam.AlignedSegment,
    reference_sequence: str,
    counts: MbiasCounts,
) -> int:
    observations = 0
    conversion_strand = ""
    if args.use_yd:
        conversion_strand = record.get_tag("YD")
    for query_pos, ref_pos in record.get_aligned_pairs(matches_only=False):
        if query_pos is None or ref_pos is None:
            continue
        if args.assay in {"emseq", "cabernet", "smc", "smch"}:
            observation = classify_emseq(
                record, query_pos, ref_pos, reference_sequence,
                args.min_base_quality, conversion_strand,
            )
        else:
            observation = classify_taps(
                record, query_pos, ref_pos, reference_sequence, args.min_base_quality
            )
        if observation is None:
            continue
        methylated, call_query_pos = observation
        add_observation(
            counts, record, call_query_pos, len(record.query_sequence), methylated,
            args.max_cycle, args.r1_original_length, args.right_aligned_read,
        )
        observations += 1
    return observations


@lru_cache(maxsize=1)
def cached_reference_sequence(reference: str, chromosome: str) -> str:
    """Cache one contig per worker rather than reloading it for every batch."""
    with pysam.FastaFile(reference) as fasta:
        return fasta.fetch(chromosome).upper()


def count_mbias_batch(
    args: argparse.Namespace, header: dict[str, object], records: list[str]
) -> Tuple[dict[Tuple[str, int], list[int]], int]:
    bam_header = pysam.AlignmentHeader.from_dict(header)
    counts: MbiasCounts = defaultdict(lambda: [0, 0])
    observations = 0
    for sam_record in records:
        record = pysam.AlignedSegment.fromstring(sam_record, bam_header)
        reference_sequence = cached_reference_sequence(
            args.reference, record.reference_name
        )
        observations += count_record_observations(
            args, record, reference_sequence, counts
        )
    return dict(counts), observations


def count_mbias_parallel(
    args: argparse.Namespace, selected_chromosomes: List[str]
) -> Tuple[MbiasCounts, int, int, int]:
    counts: MbiasCounts = defaultdict(lambda: [0, 0])
    stats = SamplingStats()
    observations = 0
    batch_count = 0
    with (
        pysam.AlignmentFile(args.bam, "rb") as bam_file,
        ProcessPoolExecutor(
            max_workers=args.jobs,
            mp_context=multiprocessing.get_context("fork"),
        ) as executor,
    ):
        header = bam_file.header.to_dict()
        pending = set()
        batch: list[str] = []

        def collect_results() -> None:
            nonlocal observations, pending
            completed, pending = wait(pending, return_when=FIRST_COMPLETED)
            for future in completed:
                partial_counts, partial_observations = future.result()
                observations += partial_observations
                for key, values in partial_counts.items():
                    counts[key][0] += values[0]
                    counts[key][1] += values[1]

        for record in selected_records(args, bam_file, selected_chromosomes, stats):
            batch.append(record.to_string())
            if len(batch) >= args.batch_size:
                pending.add(executor.submit(count_mbias_batch, args, header, batch))
                batch_count += 1
                batch = []
                if len(pending) >= args.jobs * 2:
                    collect_results()
        if batch:
            pending.add(executor.submit(count_mbias_batch, args, header, batch))
            batch_count += 1
        while pending:
            collect_results()
    print(f"[mbias] batches={batch_count} workers={min(args.jobs, batch_count)}")
    return counts, stats.records_scanned, stats.records_selected, observations


def count_mbias(
    args: argparse.Namespace, selected_chromosomes: List[str]
) -> Tuple[MbiasCounts, int, int, int]:
    if args.jobs > 1:
        return count_mbias_parallel(args, selected_chromosomes)
    counts: MbiasCounts = defaultdict(lambda: [0, 0])
    stats = SamplingStats()
    observations = 0

    with (
        pysam.AlignmentFile(args.bam, "rb") as bam_file,
        pysam.FastaFile(args.reference) as fasta,
    ):
        current_contig: Optional[str] = None
        reference_sequence = ""
        for record in selected_records(args, bam_file, selected_chromosomes, stats):
            if record.reference_name != current_contig:
                current_contig = record.reference_name
                reference_sequence = fasta.fetch(current_contig).upper()

            observations += count_record_observations(
                args, record, reference_sequence, counts
            )

    return counts, stats.records_scanned, stats.records_selected, observations


def write_tsv(path: Path, counts: MbiasCounts) -> None:
    read_order = {"R1": 0, "R2": 1}
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(
            [
                "read",
                "cycle",
                "context",
                "methylated_count",
                "unmethylated_count",
                "coverage",
                "methylation_rate",
            ]
        )
        for (read_label, cycle), values in sorted(
            counts.items(), key=lambda item: (read_order[item[0][0]], item[0][1])
        ):
            methylated, unmethylated = values
            coverage = methylated + unmethylated
            rate = methylated / coverage if coverage else math.nan
            writer.writerow(
                [
                    read_label,
                    cycle,
                    "CG",
                    methylated,
                    unmethylated,
                    coverage,
                    f"{rate:.6f}" if coverage else "NA",
                ]
            )


def write_png(
    path: Path,
    counts: MbiasCounts,
    label: str,
    assay: str,
    max_cycle: int,
    r1_original_length: int,
) -> None:
    colors = {"R1": "#FEA830", "R2": "#36B7C9"}
    fig, axis = plt.subplots(figsize=(5, 4), dpi=300)
    for read_label in ("R1", "R2"):
        points = []
        for cycle in range(1, max_cycle + 1):
            methylated, unmethylated = counts.get((read_label, cycle), (0, 0))
            coverage = methylated + unmethylated
            if coverage:
                points.append((cycle, 100 * methylated / coverage))
        if points:
            axis.plot(
                [point[0] for point in points],
                [point[1] for point in points],
                color=colors[read_label],
                label=read_label,
                linewidth=1.5,
            )
    axis.set_xlabel(
        "Cycle from original 5' end"
        if r1_original_length
        else "Cycle from trimmed 5' end",
        fontsize=10
    )
    axis.set_xlim(1, max_cycle)
    axis.set_ylim(0, 100)
    axis.set_ylabel("Methylation rate (%)", fontsize=10)
    axis.grid(alpha=0.25)
    if axis.lines:
        axis.legend(loc="best")
    fig.suptitle(f" M-bias: {label} ({assay})", fontsize=12)
    fig.tight_layout()
    fig.savefig(path, format="png")
    plt.close(fig)


def main() -> int:
    args = parse_args()
    validate_args(args)
    selected_chromosomes = parse_selected_chromosomes(args.chromosomes)
    output_dir = Path(args.output_dir)
    output_tsv = output_dir / f"{args.label}.mbias.tsv"
    output_png = output_dir / f"{args.label}.mbias.png"

    print(f"[mbias] assay={args.assay}")
    print(f"[mbias] label={args.label}")
    print(f"[mbias] bam={args.bam}")
    print(f"[mbias] reference={args.reference}")
    print(
        "[mbias] chromosomes="
        + (",".join(selected_chromosomes) if selected_chromosomes else "all")
    )
    print(f"[mbias] subsample-fraction={args.subsample_fraction}")
    print(f"[mbias] max-records={args.max_records or 'unlimited'}")
    print(f"[mbias] jobs={args.jobs}")
    print(f"[mbias] batch-size={args.batch_size}")
    print(f"[mbias] max-cycle={args.max_cycle}")
    print(f"[mbias] min-cycle-coverage={args.min_cycle_coverage}")
    print(f"[mbias] r1-original-length={args.r1_original_length or 'trimmed-relative'}")
    print(f"[mbias] right-aligned-read={args.right_aligned_read}")
    print(f"[mbias] output-tsv={output_tsv}")
    print(f"[mbias] output-png={output_png}")
    if args.dry_run:
        print("[mbias] dry-run=1")
        return 0

    if output_tsv.exists() and output_png.exists():
        print(f"[mbias] skip-existing-outputs={args.label}")
        return 0
    if output_tsv.exists() or output_png.exists():
        raise FileExistsError(
            f"[mbias] partial M-bias output exists for {args.label}; remove or rename it before retrying"
        )

    output_dir.mkdir(parents=True, exist_ok=True)
    counts, scanned, selected, observations = count_mbias(args, selected_chromosomes)
    total_cycles = len(counts)
    # keep a cycle only when coverage strictly exceeds the threshold
    counts = {
        key: values
        for key, values in counts.items()
        if sum(values) > args.min_cycle_coverage
    }
    tsv_temporary = output_tsv.with_name(f".{output_tsv.name}.tmp.{os.getpid()}")
    png_temporary = output_png.with_name(f".{output_png.name}.tmp.{os.getpid()}")
    try:
        write_tsv(tsv_temporary, counts)
        write_png(
            png_temporary,
            counts,
            args.label,
            args.assay,
            args.max_cycle,
            args.r1_original_length,
        )
        os.replace(tsv_temporary, output_tsv)
        os.replace(png_temporary, output_png)
    finally:
        tsv_temporary.unlink(missing_ok=True)
        png_temporary.unlink(missing_ok=True)

    print(
        f"[mbias] cycles-total={total_cycles} "
        f"cycles-dropped-below-coverage={total_cycles - len(counts)} "
        f"cycles-kept={len(counts)}"
    )
    print(f"[mbias] records-scanned={scanned}")
    print(f"[mbias] records-selected={selected}")
    print(f"[mbias] cpg-observations={observations}")
    print("[mbias] done")
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except (FileNotFoundError, FileExistsError, ValueError) as error:
        print(f"[mbias] error: {error}", file=sys.stderr)
        raise SystemExit(1) from error
