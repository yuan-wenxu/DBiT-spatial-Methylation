#!/usr/bin/env python3
"""Summarize DBiT methylation coverage, read metrics, and spatial heatmaps."""

from __future__ import annotations

import argparse
import csv
import gzip
import io
import json
import math
import multiprocessing
import os
import statistics
import sys
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
from contextlib import nullcontext
from itertools import groupby, pairwise
from pathlib import Path
from typing import Callable, Iterator, Optional, TypeVar

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pysam
from matplotlib.ticker import MaxNLocator, StrMethodFormatter
from PIL import Image, ImageDraw


VALID_FLAGS = {83, 99, 147, 163}
CH_CONTEXTS = ("ca", "cc", "ct")
SMC_EXCLUDED_SPOTS = frozenset({"00_01"})
FRAME_BORDER_COLOR = "#D55E00"
COLORBAR_TICK_DECIMALS = 2
MIN_COV_PARTITION_BYTES = 32 * 1024 * 1024
COV_BOUNDARY_LOOKAHEAD_BYTES = 64 * 1024
PartitionResult = TypeVar("PartitionResult")
CONTEXT_SPECS = {
    "cg": {
        "suffix": "CG",
        "mean_field": "mean_methylation",
        "site_field": "cpg_site_count",
        "site_heatmap": "cpg_site_count_heatmap.png",
        "site_title": "CpG Sites per Spot",
        "site_label": "CpG sites",
        "mean_heatmap": "mean_methylation_heatmap.png",
        "mean_violin": "mean_methylation_violin.png",
        "mean_title": "Mean CpG Methylation per Spot",
        "violin_title": "Spot Mean CpG Methylation Distribution",
        "host_mean_field": "host_spot_mean_methylation",
        "host_median_field": "host_spot_median_cpg_sites",
        "mito_mean_field": "host_mito_mean_methylation",
        "spike_mean_suffix": "mean_methylation",
    },
    **{
        context: {
            "suffix": context.upper(),
            "mean_field": f"mean_{context}_methylation",
            "site_field": f"{context}_site_count",
            "site_heatmap": f"{context}_site_count_heatmap.png",
            "site_title": f"{context.upper()} Sites per Spot",
            "site_label": f"{context.upper()} sites",
            "mean_heatmap": f"mean_{context}_methylation_heatmap.png",
            "mean_violin": f"mean_{context}_methylation_violin.png",
            "mean_title": f"Mean {context.upper()} Methylation per Spot",
            "violin_title": f"Spot Mean {context.upper()} Methylation Distribution",
            "host_mean_field": f"host_spot_mean_{context}_methylation",
            "host_median_field": f"host_spot_median_{context}_sites",
            "mito_mean_field": f"host_mito_mean_{context}_methylation",
            "spike_mean_suffix": f"mean_{context}_methylation",
        }
        for context in CH_CONTEXTS
    },
}


def parse_args(argv: Optional[list[str]] = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Generate per-spot/sample summary TSVs and spatial heatmaps."
    )
    parser.add_argument("--work-dir", required=True, help="Path to the dbitm directory.")
    parser.add_argument(
        "--assay",
        choices=("taps", "taps-v2", "emseq", "cabernet", "smc"),
        help="Assay type used to interpret spatial barcodes. Default: taps.",
    )
    parser.add_argument("--output-dir")
    parser.add_argument(
        "--jobs",
        type=int,
        default=1,
        help=(
            "Worker processes for BAM and coverage partitions. Default: 1."
        ),
    )
    parser.add_argument("--cb-tag", default="CB")
    parser.add_argument("--min-mapping-quality", type=int, default=10)
    parser.add_argument(
        "--context-mode",
        choices=("cg", "ch", "both"),
        default="cg",
        help="Coverage contexts to summarize; ch expands to CA, CC, and CT (default: cg).",
    )
    parser.add_argument("--spike-in-name", action="append", default=[])
    parser.add_argument(
        "--barcode-whitelist",
        required=True,
        type=Path,
        help="Barcode whitelist used to infer the square chip dimensions.",
    )
    parser.add_argument(
        "--frame-spot-length",
        type=int,
        default=50,
        help="Registration-frame spot side length in micrometers (default: 50).",
    )
    parser.add_argument(
        "--frame-interval",
        type=int,
        default=50,
        help="Registration-frame gap between spots in micrometers (default: 50).",
    )
    parser.add_argument(
        "--frame-pixel-length",
        type=float,
        default=0.294,
        help="Registration-frame pixel size in micrometers (default: 0.294).",
    )
    parser.add_argument("--dry-run", action="store_true")
    return parser.parse_args(argv)


def to_int(value: object) -> Optional[int]:
    if isinstance(value, bool):
        return None
    if isinstance(value, (int, float)) and math.isfinite(value):
        return int(value)
    if isinstance(value, str):
        try:
            return int(float(value.strip()))
        except ValueError:
            return None
    return None


def format_float(value: Optional[float]) -> str:
    return "NA" if value is None else f"{value:.6f}"


def format_int(value: Optional[int]) -> str:
    return "NA" if value is None else str(value)


def format_percentage(numerator: Optional[int], denominator: Optional[int]) -> str:
    if numerator is None or denominator is None or denominator <= 0:
        return "NA"
    return f"{100 * numerator / denominator:.2f}%"


def parse_cov_stats(path: Path) -> Optional[tuple[float, int]]:
    if not path.is_file():
        return None
    methylation_sum = 0.0
    site_count = 0
    with path.open(encoding="utf-8") as handle:
        for raw_line in handle:
            fields = raw_line.rstrip("\n").split("\t")
            if len(fields) < 6:
                continue
            try:
                methylation = float(fields[3])
                methylated = int(fields[4])
                unmethylated = int(fields[5])
            except ValueError:
                continue
            if methylated + unmethylated <= 0:
                continue
            methylation_sum += methylation
            site_count += 1
    if site_count == 0:
        return None
    return methylation_sum / site_count, site_count


def cov_partitions(path: Path, jobs: int) -> list[tuple[int, int]]:
    """Divide large COV files at line boundaries."""
    if not path.is_file():
        return []
    size = path.stat().st_size
    if not size:
        return []
    partition_count = min(jobs, max(1, size // MIN_COV_PARTITION_BYTES))
    if partition_count == 1:
        return [(0, size)]
    boundaries = [0]
    with path.open("rb") as handle:
        for index in range(1, partition_count):
            offset = size * index // partition_count
            if offset <= boundaries[-1]:
                continue
            handle.seek(offset - 1)
            line_end = handle.readline(COV_BOUNDARY_LOOKAHEAD_BYTES)
            boundary = handle.tell()
            if line_end.endswith(b"\n") and boundary < size:
                boundaries.append(boundary)
    boundaries.append(size)
    return list(pairwise(boundaries))


class CoveragePartition(io.FileIO):
    """Expose a byte range to the standard buffered text reader."""

    def __init__(self, path: Path, start: int, end: int) -> None:
        super().__init__(path, "rb")
        self.seek(start)
        self.remaining = end - start

    def readinto(self, buffer: bytearray | memoryview) -> int:
        size = super().readinto(memoryview(buffer)[:self.remaining])
        self.remaining -= size
        return size


def sum_barcoded_cov_partition(
    path: Path, start: int, end: int
) -> dict[str, tuple[float, int]]:
    methylation_sums: dict[str, float] = defaultdict(float)
    site_counts: dict[str, int] = defaultdict(int)
    buffered = io.BufferedReader(CoveragePartition(path, start, end))
    with io.TextIOWrapper(buffered, encoding="utf-8") as handle:
        for raw_line in handle:
            fields = raw_line.split("\t", 7)
            if len(fields) < 7:
                continue
            spot = fields[6].removesuffix("\n")
            try:
                methylation = float(fields[3])
                methylated = int(fields[4])
                unmethylated = int(fields[5])
            except ValueError:
                continue
            if not spot or methylated + unmethylated <= 0:
                continue
            methylation_sums[spot] += methylation
            site_counts[spot] += 1
    return {
        spot: (methylation_sums[spot], site_count)
        for spot, site_count in site_counts.items()
    }


def read_saturation_rate(path: Path) -> Optional[str]:
    if not path.is_file():
        return None
    with path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            value = (row.get("saturation_rate") or "").strip()
            return value or None
    return None


def load_hq_spots(path: Path) -> set[str]:
    hq_spots: set[str] = set()
    seen_spots: set[str] = set()
    with path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        has_header = "spot" in (reader.fieldnames or [])
        if not has_header:
            handle.seek(0)
            reader = csv.DictReader(handle, fieldnames=["spot"], delimiter="\t")
        for line_number, row in enumerate(reader, start=2 if has_header else 1):
            spot = (row.get("spot") or "").strip()
            is_hq = (row.get("is_hq", "1") or "").strip()
            if not spot or is_hq not in {"0", "1"} or None in row:
                raise ValueError(
                    f"invalid high-quality spot row at {path}:{line_number}"
                )
            if spot in seen_spots:
                raise ValueError(
                    f"duplicate spot in high-quality spot table at "
                    f"{path}:{line_number}: {spot}"
                )
            seen_spots.add(spot)
            if is_hq == "1":
                hq_spots.add(spot)
    return hq_spots


def load_spot_manifest(
    path: Path,
    c_to_t: bool = False,
) -> tuple[dict[str, tuple[str, str]], dict[str, str]]:
    if not path.is_file():
        raise FileNotFoundError(f"spot manifest not found: {path}")
    positions: dict[str, tuple[str, str]] = {}
    cb_to_spot: dict[str, str] = {}
    with path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"spot_id", "barcode1_index", "barcode2_index", "raw_cb"}
        if reader.fieldnames is None or not required.issubset(reader.fieldnames):
            raise ValueError(f"spot manifest lacks required columns: {path}")
        for row in reader:
            spot = (row.get("spot_id") or "").strip()
            raw_cb = (row.get("raw_cb") or "").strip().upper()
            if not spot or not raw_cb:
                continue
            row_value = to_int(row.get("barcode1_index"))
            column_value = to_int(row.get("barcode2_index"))
            if row_value is None or column_value is None:
                continue
            positions[spot] = (str(row_value), str(column_value))
            lookup_cb = raw_cb.replace("C", "T") if c_to_t else raw_cb
            cb_to_spot[lookup_cb] = spot
            cb_to_spot[lookup_cb.replace("+", "")] = spot
    if not positions:
        raise ValueError(f"spot manifest contains no usable entries: {path}")
    return positions, cb_to_spot


def is_unique_mapped(record: pysam.AlignedSegment, minimum_mapq: int) -> bool:
    if (
        record.is_unmapped
        or record.is_secondary
        or record.is_supplementary
        or record.mapping_quality < minimum_mapq
    ):
        return False
    try:
        nh = record.get_tag("NH")
    except KeyError:
        return True
    return not isinstance(nh, int) or nh <= 1


def bam_partitions(
    bam_path: Path, jobs: int
) -> list[tuple[Path, Optional[str], int, int]]:
    with pysam.AlignmentFile(str(bam_path), "rb") as bam:
        if not bam.has_index():
            return [(bam_path, None, 0, 0)]
        indexed_references = [
            (reference, length)
            for reference, length, stats in zip(
                bam.references, bam.lengths, bam.get_index_statistics()
            )
            if length > 0 and stats.mapped > 0
        ]
    partitions = []
    for reference, length in indexed_references:
        target_bases = max(1, length // jobs)
        partitions.extend(
            (bam_path, reference, start, min(start + target_bases, length))
            for start in range(0, length, target_bases)
        )
    return partitions


def bam_partition_results(
    bam_paths: list[Path],
    jobs: int,
    worker: Callable[..., PartitionResult],
    worker_args: tuple[object, ...],
) -> Iterator[PartitionResult]:
    """Process BAMs and chromosomes sequentially, forking interval workers."""
    for bam_path in bam_paths:
        partitions = (
            bam_partitions(bam_path, jobs)
            if jobs > 1 else [(bam_path, None, 0, 0)]
        )
        for reference, group in groupby(partitions, key=lambda part: part[1]):
            intervals = list(group)
            print(
                f"[summary] bam={bam_path} chrom={reference} "
                f"batch-size={intervals[0][3] - intervals[0][2]} "
                f"batches={len(intervals)} workers={min(jobs, len(intervals))}"
            )
            if jobs == 1 or len(intervals) == 1:
                for path, _, start, end in intervals:
                    yield worker(path, *worker_args, reference, start, end)
            else:
                with ProcessPoolExecutor(
                    max_workers=min(jobs, len(intervals)),
                    mp_context=multiprocessing.get_context("fork"),
                ) as executor:
                    future_to_interval = {
                        executor.submit(
                            worker, path, *worker_args, reference, start, end
                        ): (start, end)
                        for path, _, start, end in intervals
                    }
                    for future in as_completed(future_to_interval):
                        start, end = future_to_interval[future]
                        try:
                            result = future.result()
                        except Exception as exc:
                            raise RuntimeError(
                                f"bam={bam_path} chrom={reference} "
                                f"interval={start}-{end} failed: {exc}"
                            ) from exc
                        yield result


def bam_records(
    bam_path: Path, reference: Optional[str], start: int, end: int
) -> Iterator[pysam.AlignedSegment]:
    with pysam.AlignmentFile(str(bam_path), "rb") as bam:
        records = (
            bam.fetch(reference, start, end)
            if reference is not None
            else bam.fetch(until_eof=True)
        )
        for record in records:
            if reference is None or start <= record.reference_start < end:
                yield record


def count_host_bam_region(
    bam_path: Path,
    cb_tag: str,
    cb_to_spot: dict[str, str],
    minimum_mapq: int,
    selected_spots: Optional[set[str]],
    reference: Optional[str],
    start: int,
    end: int,
) -> tuple[dict[str, int], int, int]:
    spot_counts: dict[str, int] = defaultdict(int)
    mapped_reads = 0
    valid_reads = 0
    for record in bam_records(bam_path, reference, start, end):
        if not is_unique_mapped(record, minimum_mapq):
            continue
        try:
            spot = cb_to_spot.get(str(record.get_tag(cb_tag)).upper())
        except KeyError:
            spot = None
        if spot is not None:
            spot_counts[spot] += 1
        if selected_spots is None or spot in selected_spots:
            mapped_reads += 1
            if record.flag in VALID_FLAGS:
                valid_reads += 1
    return dict(spot_counts), mapped_reads, valid_reads


def count_host_metrics(
    bam_paths: list[Path],
    cb_tag: str,
    cb_to_spot: dict[str, str],
    minimum_mapq: int,
    jobs: int = 1,
    *,
    selected_spots: Optional[set[str]] = None,
) -> tuple[dict[str, int], Optional[int], Optional[int]]:
    spot_counts: dict[str, int] = defaultdict(int)
    mapped_reads = 0
    valid_reads = 0
    if any(not path.is_file() for path in bam_paths):
        return {}, None, None
    partial_metrics = bam_partition_results(
        bam_paths, jobs, count_host_bam_region,
        (cb_tag, cb_to_spot, minimum_mapq, selected_spots),
    )
    for counts, mapped, valid in partial_metrics:
        mapped_reads += mapped
        valid_reads += valid
        for spot, count in counts.items():
            spot_counts[spot] += count
    return dict(spot_counts), mapped_reads, valid_reads


def count_mapped_partition(
    path: Path, minimum_mapq: int, reference: Optional[str], start: int, end: int
) -> int:
    return sum(
        is_unique_mapped(record, minimum_mapq)
        for record in bam_records(path, reference, start, end)
    )


def count_mapped_reads(
    paths: list[Path], minimum_mapq: int, jobs: int = 1
) -> Optional[int]:
    if any(not path.is_file() for path in paths):
        return None
    return sum(
        bam_partition_results(
            paths, jobs, count_mapped_partition, (minimum_mapq,)
        )
    )


def parse_fastp_reads(path: Path) -> Optional[int]:
    if not path.is_file():
        return None
    try:
        payload = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return None
    if not isinstance(payload, dict):
        return None
    summary = payload.get("summary")
    if isinstance(summary, dict):
        before = summary.get("before_filtering")
        if isinstance(before, dict):
            value = to_int(before.get("total_reads"))
            if value is not None:
                return value
        value = to_int(summary.get("total_reads"))
        if value is not None:
            return value
    return to_int(payload.get("total_reads"))


def parse_barcoded_reads(path: Path) -> Optional[int]:
    if not path.is_file():
        return None
    try:
        payload = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return None
    if not isinstance(payload, dict):
        return None
    kept_pairs = to_int(payload.get("kept_reads"))
    return None if kept_pairs is None else kept_pairs * 2


def parse_context_cov_stats(
    context_cov_paths: dict[str, Path], jobs: int = 1
) -> dict[str, dict[str, tuple[float, int]]]:
    partitions = []
    context_totals: dict[str, dict[str, tuple[float, int]]] = {}
    for context, path in context_cov_paths.items():
        ranges = cov_partitions(path, jobs)
        partitions.extend((context, path, start, end) for start, end in ranges)
        context_totals[context] = {}
        print(
            f"[summary] {context} coverage: {path} partitions={len(ranges)}",
            flush=True,
        )
    workers = min(jobs, len(partitions))
    print(
        f"[summary] coverage-files={len(context_cov_paths)} "
        f"partitions={len(partitions)} workers={workers}",
        flush=True,
    )
    pool = (
        ProcessPoolExecutor(
            max_workers=workers,
            mp_context=multiprocessing.get_context("fork"),
        )
        if workers > 1 else nullcontext()
    )
    with pool as executor:
        futures = [
            executor.submit(sum_barcoded_cov_partition, path, start, end)
            if executor is not None else None
            for _, path, start, end in partitions
        ]
        for (context, path, start, end), future in zip(partitions, futures):
            try:
                partial = (
                    future.result() if future is not None
                    else sum_barcoded_cov_partition(path, start, end)
                )
            except Exception as exc:
                raise ValueError(
                    f"coverage={context} path={path} bytes={start}-{end} "
                    f"failed: {exc}"
                ) from exc
            totals = context_totals[context]
            for spot, (methylation_sum, count) in partial.items():
                previous_sum, previous_count = totals.get(spot, (0.0, 0))
                totals[spot] = (
                    previous_sum + methylation_sum, previous_count + count
                )
    return {
        context: {
            spot: (total / count, count) for spot, (total, count) in stats.items()
        }
        for context, stats in context_totals.items()
    }


def summarize_spots(
    context_cov_paths: dict[str, Path],
    spot_counts: dict[str, int],
    positions: dict[str, tuple[str, str]],
    excluded_spots: frozenset[str] = frozenset(),
    jobs: int = 1,
) -> list[dict[str, str]]:
    context_stats = parse_context_cov_stats(context_cov_paths, jobs)
    observed_spots = set(positions) | set(spot_counts)
    for cov_stats in context_stats.values():
        observed_spots.update(cov_stats)
    observed_spots.difference_update(excluded_spots)

    rows: list[dict[str, str]] = []
    for spot in sorted(observed_spots):
        row_index, column_index = positions.get(spot, ("NA", "NA"))
        row = {"row_index": row_index, "col_index": column_index, "spot": spot}
        for context in context_cov_paths:
            spec = CONTEXT_SPECS[context]
            stats = context_stats[context].get(spot)
            row[str(spec["mean_field"])] = format_float(stats[0] if stats else None)
            row[str(spec["site_field"])] = format_int(stats[1] if stats else None)
        row["reads"] = str(spot_counts.get(spot, 0))
        rows.append(row)
    return rows


def mean_from_rows(
    rows: list[dict[str, str]], mean_field: str, site_field: str
) -> tuple[Optional[float], Optional[float]]:
    weighted_sum = 0.0
    total_sites = 0
    counts: list[int] = []
    for row in rows:
        if row[mean_field] == "NA" or row[site_field] == "NA":
            continue
        site_count = int(row[site_field])
        if site_count <= 0:
            continue
        weighted_sum += float(row[mean_field]) * site_count
        total_sites += site_count
        counts.append(site_count)
    mean = weighted_sum / total_sites if total_sites else None
    median = statistics.median(counts) if counts else None
    return mean, float(median) if median is not None else None


def write_tsv(path: Path, fieldnames: list[str], rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(f".{path.name}.tmp.{os.getpid()}")
    try:
        with temporary.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
            writer.writeheader()
            writer.writerows(rows)
        os.replace(temporary, path)
    finally:
        temporary.unlink(missing_ok=True)


def heatmap_ticks(maximum: int) -> list[int]:
    if maximum <= 10:
        return list(range(maximum + 1))
    step = max(1, math.ceil((maximum + 1) / 10))
    ticks = list(range(0, maximum + 1, step))
    if ticks[-1] != maximum:
        ticks.append(maximum)
    return ticks


def barcode_whitelist_size(path: Path) -> int:
    if not path.is_file():
        raise FileNotFoundError(f"barcode whitelist not found: {path}")
    sequences: list[str] = []
    if path.suffix == ".gz":
        handle_context = gzip.open(path, "rt", encoding="utf-8")
    else:
        handle_context = path.open("r", encoding="utf-8")
    with handle_context as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line or line.startswith("#"):
                continue
            sequences.append(line.split()[-1].upper())
    if not sequences:
        raise ValueError(f"barcode whitelist is empty: {path}")
    if len(sequences) != len(set(sequences)):
        raise ValueError(f"barcode whitelist contains duplicate sequences: {path}")
    return len(sequences)


def registration_frame_site_field(rows: list[dict[str, str]]) -> str:
    for field in ("cpg_site_count", "ca_site_count"):
        if any(row.get(field, "NA") not in {"", "NA"} for row in rows):
            return field
    raise ValueError("registration frame requires CG or CA site counts")


def write_registration_frame(
    rows: list[dict[str, str]],
    field: str,
    output: Path,
    chip_size: int,
    spot_length: int,
    interval: int,
    pixel_length: float,
) -> tuple[int, int]:
    pitch = spot_length + interval
    frame_length_um = chip_size * spot_length + (chip_size - 1) * interval
    frame_length_pixels = int(frame_length_um / pixel_length)
    if frame_length_pixels < 1:
        raise ValueError(
            "registration-frame pixel size is larger than the physical frame"
        )

    points: list[tuple[int, int, float]] = []
    occupied: set[tuple[int, int]] = set()
    for summary_row in rows:
        value_text = summary_row.get(field, "NA")
        row_text = summary_row.get("row_index", "NA")
        column_text = summary_row.get("col_index", "NA")
        if value_text in {"", "NA"} or row_text == "NA" or column_text == "NA":
            continue
        row_index = int(row_text)
        column_index = int(column_text)
        value = float(value_text)
        if not math.isfinite(value) or value < 0:
            raise ValueError(
                f"invalid {field} value for spot {summary_row.get('spot', '')}: "
                f"{value_text}"
            )
        if not (0 <= row_index < chip_size and 0 <= column_index < chip_size):
            raise ValueError(
                f"spot {summary_row.get('spot', '')} is outside the "
                f"{chip_size}x{chip_size} whitelist-derived chip"
            )
        position = (row_index, column_index)
        if position in occupied:
            raise ValueError(
                f"duplicate registration-frame position: {row_index}_{column_index}"
            )
        occupied.add(position)
        points.append((row_index, column_index, value))

    if not points:
        raise ValueError(f"registration frame has no usable {field} values")

    maximum = max(value for _, _, value in points)
    color_map = plt.get_cmap("magma")
    palette = [0] * (256 * 3)
    for palette_index in range(1, 255):
        fraction = (palette_index - 1) / 253
        red, green, blue, _ = color_map(fraction, bytes=True)
        offset = palette_index * 3
        palette[offset : offset + 3] = [red, green, blue]
    border_rgb = matplotlib.colors.to_rgb(FRAME_BORDER_COLOR)
    palette[255 * 3 : 256 * 3] = [round(channel * 255) for channel in border_rgb]

    frame = Image.new(
        "P", (frame_length_pixels, frame_length_pixels), color=0
    )
    frame.putpalette(palette)
    frame.info["transparency"] = 0
    draw = ImageDraw.Draw(frame)
    for row_index, column_index, value in points:
        display_column = chip_size - 1 - column_index
        x_start = int(display_column * pitch / pixel_length)
        y_start = int(row_index * pitch / pixel_length)
        x_end = int((display_column * pitch + spot_length) / pixel_length)
        y_end = int((row_index * pitch + spot_length) / pixel_length)
        normalized = value / maximum if maximum else 0.0
        color_index = 1 + round(normalized * 253)
        draw.rectangle(
            [x_start, y_start, x_end - 1, y_end - 1],
            fill=color_index,
        )

    draw.rectangle(
        [0, 0, frame_length_pixels - 1, frame_length_pixels - 1],
        outline=255,
        width=min(10, frame_length_pixels),
    )

    output.parent.mkdir(parents=True, exist_ok=True)
    temporary = output.with_name(f".{output.name}.tmp.{os.getpid()}")
    try:
        frame.save(temporary, format="PNG")
        os.replace(temporary, output)
    finally:
        temporary.unlink(missing_ok=True)
    return frame.size


def write_registration_mask(output: Path, size: tuple[int, int]) -> None:
    mask = Image.new("L", size, color=0)
    output.parent.mkdir(parents=True, exist_ok=True)
    temporary = output.with_name(f".{output.name}.tmp.{os.getpid()}")
    try:
        mask.save(temporary, format="PNG")
        os.replace(temporary, output)
    finally:
        temporary.unlink(missing_ok=True)


def write_heatmap(
    rows: list[dict[str, str]],
    field: str,
    output: Path,
    title: str,
    colorbar_label: str,
    cmap_name: str,
    *,
    vmin: Optional[float] = 0.0,
) -> None:
    points: list[tuple[int, int, float]] = []
    for row in rows:
        if (
            row[field] == "NA"
            or row["row_index"] == "NA"
            or row["col_index"] == "NA"
        ):
            continue
        value = float(row[field])
        if math.isfinite(value):
            points.append(
                (int(row["row_index"]), int(row["col_index"]), value)
            )
    figure, axis = plt.subplots(figsize=(6, 5))
    if not points:
        axis.axis("off")
        axis.text(0.5, 0.5, "No valid data", ha="center", va="center")
        axis.set_title(title)
    else:
        max_row = max(point[0] for point in points)
        max_column = max(point[1] for point in points)
        matrix = [
            [math.nan for _ in range(max_column + 1)]
            for _ in range(max_row + 1)
        ]
        for row_index, column_index, value in points:
            matrix[row_index][column_index] = value
        cmap = plt.get_cmap(cmap_name).copy()
        cmap.set_bad("#f2f2f2")
        image = axis.imshow(
            matrix,
            origin="upper",
            interpolation="nearest",
            aspect="equal",
            cmap=cmap,
            vmin=vmin,
        )
        axis.invert_xaxis()
        axis.set_xticks(heatmap_ticks(max_column))
        axis.set_yticks(heatmap_ticks(max_row))
        axis.set_xlabel("Column index", fontsize=8)
        axis.set_ylabel("Row index", fontsize=8)
        axis.set_title(title, fontsize=12)
        ticks = None
        decimals = COLORBAR_TICK_DECIMALS
        if vmin is None:
            lower, upper = image.get_clim()
            ticks = [lower]
            if lower < upper:
                padding = (upper - lower) / 10
                ticks.extend(
                    tick
                    for tick in MaxNLocator(nbins=5).tick_values(lower, upper)
                    if lower + padding <= tick <= upper - padding
                )
                ticks.append(upper)
                decimals = max(decimals, -math.floor(math.log10(padding)))
            else:
                decimals = 6
                constant_cmap = matplotlib.colors.ListedColormap([cmap(0.5)])
                constant_cmap.set_bad(cmap.get_bad())
                image.set_cmap(constant_cmap)
        colorbar = figure.colorbar(
            image,
            ax=axis,
            shrink=0.9,
            ticks=ticks,
            format=StrMethodFormatter(f"{{x:.{decimals}f}}"),
        )
        colorbar.set_label(colorbar_label)
    figure.tight_layout()
    temporary = output.with_name(f".{output.name}.tmp.{os.getpid()}")
    try:
        figure.savefig(temporary, format="png", dpi=200)
        os.replace(temporary, output)
    finally:
        plt.close(figure)
        temporary.unlink(missing_ok=True)


def write_methylation_violin(
    rows: list[dict[str, str]],
    output: Path,
    field: str,
    title: str,
) -> None:
    values: list[float] = []
    for row in rows:
        text = row[field]
        if text == "NA":
            continue
        value = float(text)
        if math.isfinite(value):
            values.append(value)

    figure, axis = plt.subplots(figsize=(4, 5))
    if not values:
        axis.axis("off")
        axis.text(0.5, 0.5, "No valid data", ha="center", va="center")
        axis.set_title(title)
    else:
        if len(set(values)) > 1:
            violin = axis.violinplot(
                values,
                positions=[1],
                widths=0.7,
                showmeans=True,
                showmedians=True,
                showextrema=True,
            )
            for body in violin["bodies"]:
                body.set_facecolor("tab:blue")
                body.set_edgecolor("black")
                body.set_alpha(0.7)
        else:
            axis.scatter([1], [values[0]], color="tab:blue", s=35, zorder=3)
            axis.hlines(values[0], 0.8, 1.2, color="black", linewidth=1.5)
        axis.set_xticks(
            [1],
            [f"Covered spots\n(n={len(values)})"],
        )
        axis.set_xlim(0.5, 1.5)
        axis.set_ylabel("Mean methylation (%)", fontsize=10)
        axis.set_title(title, fontsize=12)
        axis.grid(axis="y", alpha=0.25)

    figure.tight_layout()
    temporary = output.with_name(f".{output.name}.tmp.{os.getpid()}")
    try:
        figure.savefig(temporary, format="png", dpi=200)
        os.replace(temporary, output)
    finally:
        plt.close(figure)
        temporary.unlink(missing_ok=True)


def main(argv: Optional[list[str]] = None) -> int:
    args = parse_args(argv)
    if args.min_mapping_quality < 0:
        print("[summary] error: --min-mapping-quality must be >= 0", file=sys.stderr)
        return 1
    if args.jobs < 1:
        print("[summary] error: --jobs must be >= 1", file=sys.stderr)
        return 1
    if args.frame_spot_length <= 0:
        print("[summary] error: --frame-spot-length must be > 0", file=sys.stderr)
        return 1
    if args.frame_interval < 0:
        print("[summary] error: --frame-interval must be >= 0", file=sys.stderr)
        return 1
    if not math.isfinite(args.frame_pixel_length) or args.frame_pixel_length <= 0:
        print("[summary] error: --frame-pixel-length must be > 0", file=sys.stderr)
        return 1
    try:
        chip_size = barcode_whitelist_size(args.barcode_whitelist)
    except (OSError, ValueError) as error:
        print(f"[summary] error: {error}", file=sys.stderr)
        return 1
    work_dir = Path(args.work_dir)
    output_dir = Path(args.output_dir) if args.output_dir else work_dir / "summary"
    coverage_dir = work_dir / "coverage"
    manifest_path = coverage_dir / "spot_manifest.tsv"
    hq_spots_path = work_dir / "saturation" / "per_spot_hq.tsv"
    if args.assay in {"smc", "taps-v2"}:
        host_bam_dir = work_dir / (
            "smc_xxx_filter" if args.assay == "smc" else "pooled"
        )
        host_bams = [
            host_bam_dir / "pooled.watson.cb.bam",
            host_bam_dir / "pooled.crick.cb.bam",
        ]
    else:
        host_bams = [work_dir / "pooled" / "pooled.cb.bam"]
    saturation_summary = work_dir / "saturation" / "saturation_summary.tsv"
    if args.context_mode == "cg":
        contexts = ["cg"]
    elif args.context_mode == "ch":
        contexts = list(CH_CONTEXTS)
    else:
        contexts = ["cg", *CH_CONTEXTS]
    host_cov_paths = {
        context: (
            coverage_dir
            / "host"
            / f"host.{CONTEXT_SPECS[context]['suffix']}.cov"
        )
        for context in contexts
    }
    spike_names = list(
        dict.fromkeys(name.strip() for name in args.spike_in_name if name.strip())
    )
    if not spike_names:
        discovered_spikes: set[str] = set()
        for context in contexts:
            suffix = str(CONTEXT_SPECS[context]["suffix"])
            for path in coverage_dir.glob(f"*.{suffix}.cov"):
                name = path.name.removesuffix(f".{suffix}.cov")
                if name == "host_mito" or name.endswith((".watson", ".crick")):
                    continue
                discovered_spikes.add(name)
        spike_names = sorted(discovered_spikes)

    print(f"[summary] work-dir={work_dir}")
    print(f"[summary] assay={args.assay}")
    print(f"[summary] context-mode={args.context_mode}")
    print(f"[summary] jobs={args.jobs}")
    print(f"[summary] barcode-whitelist={args.barcode_whitelist}")
    print(f"[summary] chip-size={chip_size}x{chip_size}")
    print(f"[summary] frame-spot-length={args.frame_spot_length}")
    print(f"[summary] frame-interval={args.frame_interval}")
    print(f"[summary] frame-pixel-length={args.frame_pixel_length}")
    excluded_spots = SMC_EXCLUDED_SPOTS if args.assay == "smc" else frozenset()
    print(
        "[summary] excluded-spots="
        + (",".join(sorted(excluded_spots)) if excluded_spots else "none")
    )
    print(
        "[summary] host-bams="
        + ",".join(str(path) for path in host_bams)
    )
    for context in contexts:
        print(f"[summary] host-{context}-cov={host_cov_paths[context]}")
    print(f"[summary] spike-names={','.join(spike_names) if spike_names else 'none'}")
    print(f"[summary] saturation-summary={saturation_summary}")
    print(f"[summary] hq-spots={hq_spots_path}")
    print(f"[summary] output-dir={output_dir}")
    if args.dry_run:
        print("[summary] dry-run=1")
        return 0

    try:
        try:
            hq_spots = load_hq_spots(hq_spots_path)
        except FileNotFoundError:
            hq_spots = None
        positions, cb_to_spot = load_spot_manifest(
            manifest_path,
            c_to_t=args.assay in {"emseq", "cabernet"},
        )
        spot_counts, host_mapped, host_valid = count_host_metrics(
            host_bams,
            args.cb_tag,
            cb_to_spot,
            args.min_mapping_quality,
            args.jobs,
            selected_spots=(
                hq_spots - excluded_spots if hq_spots is not None else None
            ),
        )
        per_spot_rows = summarize_spots(
            host_cov_paths,
            spot_counts,
            positions,
            excluded_spots,
            jobs=args.jobs,
        )
        if not per_spot_rows:
            raise ValueError("no per-spot coverage or CB-tagged reads were found")
        if hq_spots is None:
            selected_spot_rows = per_spot_rows
            print(
                f"[summary] HQ list missing, using all {len(per_spot_rows)} spots"
            )
        else:
            selected_spot_rows = [
                row for row in per_spot_rows if row["spot"] in hq_spots
            ]
            print(
                f"[summary] selected-hq-spots={len(selected_spot_rows)}/"
                f"{len(hq_spots)} listed"
            )
        output_dir.mkdir(parents=True, exist_ok=True)
        per_spot_path = output_dir / "per_spot_summary.tsv"
        per_spot_fields = ["row_index", "col_index", "spot"]
        for context in contexts:
            spec = CONTEXT_SPECS[context]
            per_spot_fields.extend([str(spec["mean_field"]), str(spec["site_field"])])
        per_spot_fields.append("reads")
        write_tsv(
            per_spot_path,
            per_spot_fields,
            per_spot_rows,
        )
        frame_field = registration_frame_site_field(per_spot_rows)
        frame_width, frame_height = write_registration_frame(
            per_spot_rows,
            frame_field,
            output_dir / "frame_site_count.png",
            chip_size,
            args.frame_spot_length,
            args.frame_interval,
            args.frame_pixel_length,
        )
        write_registration_mask(
            output_dir / "mask.png",
            (frame_width, frame_height),
        )
        print(f"[summary] frame-site-field={frame_field}")
        print(f"[summary] frame-size={frame_width}x{frame_height}")
        print(f"[summary] mask-size={frame_width}x{frame_height}")

        sample_row: dict[str, str] = {
            "saturation_rate": read_saturation_rate(saturation_summary) or "NA"
        }
        for context in contexts:
            spec = CONTEXT_SPECS[context]
            host_mean, host_median_sites = mean_from_rows(
                selected_spot_rows,
                str(spec["mean_field"]),
                str(spec["site_field"]),
            )
            suffix = str(spec["suffix"])
            mito_stats = parse_cov_stats(coverage_dir / f"host_mito.{suffix}.cov")
            sample_row[str(spec["host_mean_field"])] = format_float(host_mean)
            sample_row[str(spec["host_median_field"])] = format_float(host_median_sites)
            sample_row[str(spec["mito_mean_field"])] = format_float(
                mito_stats[0] if mito_stats else None
            )
            for spike_name in spike_names:
                stats = parse_cov_stats(coverage_dir / f"{spike_name}.{suffix}.cov")
                sample_row[f"{spike_name}_{spec['spike_mean_suffix']}"] = format_float(
                    stats[0] if stats else None
                )
        raw_reads = parse_fastp_reads(work_dir / "fastp" / "fastp.json")
        barcoded_reads = parse_barcoded_reads(work_dir / "barcode" / "stats.json")
        sample_row.update(
            {
                "raw_reads": format_int(raw_reads),
                "barcoded_reads": format_int(barcoded_reads),
                "barcoded_reads_rate": format_percentage(barcoded_reads, raw_reads),
                "host_mapped_reads": format_int(host_mapped),
            }
        )
        for spike_name in spike_names:
            if args.assay == "smc":
                spike_bams = [
                    work_dir
                    / "smc_xxx_filter"
                    / f"pooled.watson.{spike_name}.bam",
                    work_dir
                    / "smc_xxx_filter"
                    / f"pooled.crick.{spike_name}.bam",
                ]
            else:
                spike_bams = [
                    work_dir / "pooled" / f"pooled.{spike_name}.bam"
                ]
            mapped = count_mapped_reads(
                spike_bams, args.min_mapping_quality, args.jobs
            )
            sample_row[f"{spike_name}_mapped_reads"] = format_int(mapped)
        sample_row["host_valid_reads"] = format_int(host_valid)
        sample_row["valid_reads_rate"] = format_percentage(host_valid, raw_reads)
        write_tsv(
            output_dir / "sample_summary.tsv",
            list(sample_row),
            [sample_row],
        )
        write_heatmap(
            selected_spot_rows,
            "reads",
            output_dir / "reads_heatmap.png",
            "Reads per Spot",
            "Reads",
            "Reds",
        )
        for context in contexts:
            spec = CONTEXT_SPECS[context]
            write_heatmap(
                selected_spot_rows,
                str(spec["site_field"]),
                output_dir / str(spec["site_heatmap"]),
                str(spec["site_title"]),
                str(spec["site_label"]),
                "magma",
            )
            write_heatmap(
                selected_spot_rows,
                str(spec["mean_field"]),
                output_dir / str(spec["mean_heatmap"]),
                str(spec["mean_title"]),
                f"Mean {context.upper()} methylation (%)",
                "coolwarm",
                vmin=None,
            )
            write_methylation_violin(
                selected_spot_rows,
                output_dir / str(spec["mean_violin"]),
                str(spec["mean_field"]),
                str(spec["violin_title"]),
            )
    except (OSError, ValueError) as error:
        print(f"[summary] error: {error}", file=sys.stderr)
        return 1

    print(f"[summary] per-spot-rows={len(per_spot_rows)}")
    print(f"[summary] output={output_dir}")
    print("[summary] done")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
