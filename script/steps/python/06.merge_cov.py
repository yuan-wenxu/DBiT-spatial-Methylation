#!/usr/bin/env python3
"""Merge independently called Watson/Crick coverage files."""

from __future__ import annotations

import argparse
import heapq
import io
import multiprocessing
import os
import shutil
import sys
import tempfile
from concurrent.futures import ProcessPoolExecutor
from contextlib import ExitStack
from dataclasses import dataclass
from itertools import pairwise
from pathlib import Path
from typing import BinaryIO, Iterable, Iterator, TextIO


MIN_BYTES_PER_WORKER = 32 * 1024 * 1024
MAX_INDEX_LINE_BYTES = 64 * 1024
CoverageKey = tuple[object, ...]
ByteRange = tuple[int, int]


@dataclass(frozen=True)
class CoverageRow:
    key: CoverageKey
    chrom: str
    start: int
    end: int
    methylated: int
    unmethylated: int
    trailing: tuple[str, ...]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Merge coordinate-compatible coverage calls by summing methylated "
            "and unmethylated counts."
        )
    )
    parser.add_argument("--input", action="append", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--chromosomes", required=True)
    parser.add_argument(
        "--spatial",
        action="store_true",
        help="Input is host coverage ordered by spot and then position.",
    )
    parser.add_argument("--reference", type=Path)
    parser.add_argument("--batch-size", type=int)
    parser.add_argument(
        "--jobs",
        type=int,
        help="Caller job count and worker limit for spatial coverage merging.",
    )
    return parser.parse_args()


def chromosome_order(raw: str) -> dict[str, int]:
    names = [name.strip() for name in raw.split(",") if name.strip()]
    if not names or len(names) != len(set(names)):
        raise ValueError("--chromosomes must contain unique chromosome names")
    return {name: index for index, name in enumerate(names)}


def spatial_batch_sizes(
    reference: Path | None,
    configured_batch_size: int | None,
    jobs: int | None,
    order: dict[str, int],
) -> dict[str, int]:
    if reference is None or configured_batch_size is None or jobs is None:
        raise ValueError("--spatial requires --reference, --batch-size, and --jobs")
    if configured_batch_size <= 0 or jobs <= 0:
        raise ValueError("--batch-size and --jobs must be greater than zero")
    fai = Path(str(reference) + ".fai")
    if not fai.is_file():
        raise FileNotFoundError(fai)
    lengths: dict[str, int] = {}
    with fai.open(encoding="utf-8") as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) >= 2 and fields[0] in order:
                lengths[fields[0]] = int(fields[1])
    missing = [name for name in order if name not in lengths]
    if missing:
        raise ValueError(
            "selected chromosomes absent from FASTA index: " + ",".join(missing)
        )
    return {
        name: min(configured_batch_size, max(1, length // jobs))
        for name, length in lengths.items()
    }


def rows(
    handle: Iterable[str],
    path: Path | str,
    order: dict[str, int],
    spatial: bool,
    batch_sizes: dict[str, int],
) -> Iterator[CoverageRow]:
    previous_key: CoverageKey | None = None
    for line_number, line in enumerate(handle, start=1):
        fields = line.rstrip("\n").split("\t")
        if len(fields) < 6:
            raise ValueError(f"{path}:{line_number}: expected at least 6 columns")
        chrom = fields[0]
        try:
            chrom_index = order[chrom]
            start = int(fields[1])
            end = int(fields[2])
            methylated = int(fields[4])
            unmethylated = int(fields[5])
        except KeyError as error:
            raise ValueError(
                f"{path}:{line_number}: chromosome {chrom!r} is not selected"
            ) from error
        except ValueError as error:
            raise ValueError(
                f"{path}:{line_number}: invalid coordinate or count"
            ) from error
        if methylated < 0 or unmethylated < 0:
            raise ValueError(f"{path}:{line_number}: counts must be non-negative")
        trailing = tuple(fields[6:])
        if spatial:
            if not trailing:
                raise ValueError(
                    f"{path}:{line_number}: spatial coverage lacks a spot column"
                )
            batch_index = start // batch_sizes[chrom]
            key = (
                chrom_index,
                batch_index,
                trailing[0],
                start,
                end,
                *trailing[1:],
            )
        else:
            key = (chrom_index, start, end, *trailing)
        if previous_key is not None and key < previous_key:
            raise ValueError(f"{path}:{line_number}: input is not in caller order")
        previous_key = key
        yield CoverageRow(
            key, chrom, start, end, methylated, unmethylated, trailing
        )


def write_row(handle: TextIO, row: CoverageRow, methylated: int, unmethylated: int) -> None:
    total = methylated + unmethylated
    percentage = round(100.0 * methylated / total, 2) if total else 0.0
    fields = [
        row.chrom,
        str(row.start),
        str(row.end),
        f"{percentage:.2f}",
        str(methylated),
        str(unmethylated),
        *row.trailing,
    ]
    handle.write("\t".join(fields) + "\n")


def key_at_or_after(
    handle: BinaryIO,
    offset: int,
    order: dict[str, int],
    batch_sizes: dict[str, int],
) -> tuple[int, CoverageKey | None]:
    handle.seek(max(0, offset - 1))
    if offset:
        tail = handle.readline(MAX_INDEX_LINE_BYTES)
        if len(tail) == MAX_INDEX_LINE_BYTES and not tail.endswith(b"\n"):
            raise ValueError("coverage line exceeds index lookahead")
    start = handle.tell()
    line = handle.readline(MAX_INDEX_LINE_BYTES)
    if not line:
        return start, None
    if len(line) == MAX_INDEX_LINE_BYTES and not line.endswith(b"\n"):
        raise ValueError("coverage line exceeds index lookahead")
    content = line.removesuffix(b"\n").removesuffix(b"\r")
    if b"\r" in content:
        raise ValueError("coverage contains CR-only line endings")
    line_rows = rows((content.decode("utf-8"),), "index", order, True, batch_sizes)
    return start, next(line_rows).key


def find_key_offset(
    handle: BinaryIO,
    size: int,
    target: CoverageKey,
    order: dict[str, int],
    batch_sizes: dict[str, int],
) -> int:
    """Find the first row whose merge key is at least the target key."""
    low, high = 0, size
    while low < high:
        midpoint = (low + high) // 2
        _, key = key_at_or_after(handle, midpoint, order, batch_sizes)
        if key is None or key >= target:
            high = midpoint
        else:
            low = midpoint + 1
    return key_at_or_after(handle, low, order, batch_sizes)[0]


def spatial_ranges(
    inputs: list[Path],
    sizes: list[int],
    order: dict[str, int],
    batch_sizes: dict[str, int],
    workers: int,
) -> list[tuple[ByteRange, ...]]:
    """Choose shared key boundaries, then seek to them in each input."""
    try:
        with ExitStack() as stack:
            handles = [stack.enter_context(path.open("rb")) for path in inputs]
            boundaries: set[CoverageKey] = set()
            for handle, size in zip(handles, sizes):
                for index in range(1, workers):
                    offset = size * index // workers
                    if offset:
                        _, key = key_at_or_after(
                            handle, offset, order, batch_sizes
                        )
                        if key is not None:
                            boundaries.add(key)
            keys = sorted(boundaries)
            input_ranges = []
            for handle, size in zip(handles, sizes):
                offsets = [0]
                offsets.extend(
                    find_key_offset(handle, size, key, order, batch_sizes)
                    for key in keys
                )
                offsets.append(size)
                input_ranges.append(pairwise(offsets))
            return [
                ranges for ranges in zip(*input_ranges)
                if any(start < end for start, end in ranges)
            ]
    except ValueError:
        # The serial reader handles unusual line endings and reports bad rows
        # with their original line numbers.
        return []


class CoveragePartition(io.FileIO):
    """Limit buffered reads to the assigned byte range."""

    def __init__(self, path: Path, start: int, end: int) -> None:
        super().__init__(path, "rb")
        self.seek(start)
        self.remaining = end - start

    def readinto(self, buffer: bytearray | memoryview) -> int:
        size = super().readinto(memoryview(buffer)[:self.remaining])
        self.remaining -= size
        return size


def merge_partition(
    inputs: list[Path],
    output: Path,
    order: dict[str, int],
    spatial: bool,
    batch_sizes: dict[str, int],
    ranges: tuple[ByteRange, ...] | None = None,
) -> tuple[int, int, CoverageKey | None, CoverageKey | None]:
    input_rows = 0
    output_rows = 0
    first_key = None
    current: CoverageRow | None = None
    with ExitStack() as stack:
        iterators = []
        for index, path in enumerate(inputs):
            source = str(path)
            if ranges is None:
                handle = stack.enter_context(path.open(encoding="utf-8"))
            else:
                start, end = ranges[index]
                if start == end:
                    continue
                buffer = io.BufferedReader(CoveragePartition(path, start, end))
                handle = stack.enter_context(
                    io.TextIOWrapper(buffer, encoding="utf-8")
                )
                if start:
                    source += f" (partition starting at byte {start})"
            iterators.append(rows(handle, source, order, spatial, batch_sizes))
        merged = heapq.merge(*iterators, key=lambda row: row.key)
        with output.open("w", encoding="utf-8", newline="") as destination:
            methylated = 0
            unmethylated = 0
            for row in merged:
                input_rows += 1
                if current is None:
                    first_key = row.key
                elif row.key != current.key:
                    write_row(destination, current, methylated, unmethylated)
                    output_rows += 1
                    methylated = 0
                    unmethylated = 0
                current = row
                methylated += row.methylated
                unmethylated += row.unmethylated
            if current is not None:
                write_row(destination, current, methylated, unmethylated)
                output_rows += 1
    last_key = current.key if current is not None else None
    return input_rows, output_rows, first_key, last_key


def merge_parallel(
    inputs: list[Path],
    output: Path,
    order: dict[str, int],
    batch_sizes: dict[str, int],
    partitions: list[tuple[ByteRange, ...]],
    workers: int,
) -> tuple[int, int]:
    paths = [output] + [
        output.with_name(f"part-{index}.cov")
        for index in range(1, len(partitions))
    ]
    with ProcessPoolExecutor(
        max_workers=workers,
        mp_context=multiprocessing.get_context("fork"),
    ) as executor:
        futures = [
            executor.submit(
                merge_partition, inputs, path, order, True, batch_sizes, ranges
            )
            for path, ranges in zip(paths, partitions)
        ]
        input_rows, output_rows, _, previous_key = futures[0].result()
        with output.open("ab") as destination:
            for path, future in zip(paths[1:], futures[1:]):
                part_inputs, part_outputs, first_key, last_key = future.result()
                if first_key is None:
                    continue
                if previous_key is not None and previous_key >= first_key:
                    raise ValueError(
                        "partition boundaries are not in caller order"
                    )
                with path.open("rb") as source:
                    shutil.copyfileobj(source, destination, length=16 * 1024**2)
                path.unlink()
                previous_key = last_key
                input_rows += part_inputs
                output_rows += part_outputs
    return input_rows, output_rows


def merge_files(
    inputs: list[Path],
    output: Path,
    order: dict[str, int],
    spatial: bool,
    batch_sizes: dict[str, int],
    jobs: int = 1,
) -> tuple[int, int]:
    sizes = []
    for path in inputs:
        if not path.is_file():
            raise FileNotFoundError(path)
        sizes.append(path.stat().st_size)
    worker_limit = min(jobs, max(1, sum(sizes) // MIN_BYTES_PER_WORKER))
    partitions = (
        spatial_ranges(inputs, sizes, order, batch_sizes, worker_limit)
        if spatial and worker_limit > 1 else []
    )
    workers = min(worker_limit, max(1, len(partitions)))
    print(
        f"[merge-cov] output={output} partitions={max(1, len(partitions))} "
        f"workers={workers}",
        flush=True,
    )
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(
        prefix=".merge-cov-", dir=output.parent
    ) as tmp:
        temporary = Path(tmp) / "merged.cov"
        if workers > 1:
            counts = merge_parallel(
                inputs, temporary, order, batch_sizes, partitions, workers
            )
        else:
            input_rows, output_rows, _, _ = merge_partition(
                inputs, temporary, order, spatial, batch_sizes
            )
            counts = input_rows, output_rows
        os.replace(temporary, output)
    return counts


def main() -> int:
    args = parse_args()
    try:
        order = chromosome_order(args.chromosomes)
        batch_sizes = (
            spatial_batch_sizes(args.reference, args.batch_size, args.jobs, order)
            if args.spatial
            else {}
        )
        input_rows, output_rows = merge_files(
            args.input, args.output, order, args.spatial, batch_sizes,
            args.jobs if args.spatial else 1,
        )
    except (FileNotFoundError, OSError, ValueError) as error:
        print(f"[merge-cov] error: {error}", file=sys.stderr)
        return 1
    print(
        f"[merge-cov] inputs={len(args.input)} input-rows={input_rows} "
        f"output-rows={output_rows} output={args.output}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
