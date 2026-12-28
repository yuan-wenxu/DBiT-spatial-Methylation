"""Build and call the optional HTSlib methylation counting backend."""

from __future__ import annotations

import ctypes as ct
import fcntl
import hashlib
import os
import struct
import subprocess
import sys
import tempfile
from pathlib import Path


class CallOptions(ct.Structure):
    _fields_ = [
        ("bam_path", ct.c_char_p),
        ("chrom", ct.c_char_p),
        ("reference", ct.c_char_p),
        ("cb_tag", ct.c_char_p),
        ("start", ct.c_int64),
        ("stop", ct.c_int64),
        ("reference_start", ct.c_int64),
        ("reference_length", ct.c_int64),
        ("r1_left", ct.c_int64),
        ("r1_right", ct.c_int64),
        ("r2_left", ct.c_int64),
        ("r2_right", ct.c_int64),
        ("min_base_quality", ct.c_uint32),
        ("min_mapping_quality", ct.c_int),
        ("max_depth", ct.c_int),
        ("call_cg", ct.c_int),
        ("call_ch", ct.c_int),
        ("methylated_when_retained", ct.c_int),
    ]


class SpotCounts(ct.Structure):
    _fields_ = [
        ("barcode", ct.c_char_p),
        ("rows", ct.c_void_p),
        ("length", ct.c_size_t),
        ("capacity", ct.c_size_t),
    ]


class CallCounts(ct.Structure):
    _fields_ = [
        ("spots", ct.POINTER(SpotCounts)),
        ("length", ct.c_size_t),
        ("capacity", ct.c_size_t),
    ]


CALL_ROW = struct.Struct("@qIII0q")
CG = 1
CH_CONTEXTS = {
    2: ("CA", "+"), 3: ("CC", "+"), 4: ("CT", "+"),
    5: ("CA", "-"), 6: ("CC", "-"), 7: ("CT", "-"),
}
CgCounts = dict[str, dict[int, list[int]]]
ChCounts = dict[str, dict[int, tuple[int, int, str, str]]]

SOURCE = Path(__file__).resolve().parents[1] / "c" / "06.methy_caller.c"
PREFIX = Path(sys.prefix).resolve()


def installed_library_path(source_bytes: bytes) -> Path:
    library_dir = PREFIX / "lib"
    fingerprint = hashlib.sha256(source_bytes)
    with (library_dir / "libhts.so").open("rb") as handle:
        fingerprint.update(hashlib.file_digest(handle, "sha256").digest())
    return library_dir / "dbitm" / f"methy_caller-{fingerprint.hexdigest()}.so"


def install_library() -> tuple[Path, bool]:
    source_bytes = SOURCE.read_bytes()
    library_path = installed_library_path(source_bytes)
    if library_path.is_file():
        return library_path, False

    install_dir = library_path.parent
    install_dir.mkdir(parents=True, exist_ok=True)
    with (install_dir / "methy_caller.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        if library_path.is_file():
            return library_path, False
        compiler = PREFIX / "bin" / "x86_64-conda-linux-gnu-gcc"
        if not compiler.is_file():
            raise RuntimeError(f"Pixi C compiler is missing: {compiler}")
        with tempfile.TemporaryDirectory(
            prefix=".methy-caller-", dir=install_dir
        ) as directory:
            build_dir = Path(directory)
            build_source = build_dir / SOURCE.name
            build_source.write_bytes(source_bytes)
            build_library = build_dir / library_path.name
            command = [
                str(compiler), "-std=c11", "-O3", "-Wall", "-Wextra",
                "-fPIC", "-shared", "-I", str(PREFIX / "include"),
                str(build_source), "-L", str(PREFIX / "lib"),
                "-Wl,-rpath,$ORIGIN/..", "-Wl,-z,defs", "-lhts",
                "-o", str(build_library),
            ]
            try:
                subprocess.run(
                    command, check=True, capture_output=True, text=True,
                )
            except subprocess.CalledProcessError as exc:
                raise RuntimeError(
                    f"could not build C caller\n{exc.stderr.strip()}"
                ) from exc
            build_library.replace(library_path)
    return library_path, True


class NativeCaller:
    def __init__(self) -> None:
        library_path = installed_library_path(SOURCE.read_bytes())
        if not library_path.is_file():
            raise RuntimeError(
                "C caller is not installed for this source and HTSlib. "
                "Run 'pixi run build-c-caller' from the repository."
            )
        self.library = ct.CDLL(str(library_path))
        self.library.dbitm_count_interval.argtypes = [
            ct.POINTER(CallOptions), ct.POINTER(CallCounts),
        ]
        self.library.dbitm_count_interval.restype = ct.c_char_p
        self.library.dbitm_free_counts.argtypes = [ct.POINTER(CallCounts)]
        self.library.dbitm_free_counts.restype = None
        self.library.hts_version.argtypes = []
        self.library.hts_version.restype = ct.c_char_p
        self.htslib_version = self.library.hts_version().decode()

    def count_interval(
        self,
        bam_path: str,
        chrom: str,
        sequence: str,
        start: int,
        stop: int,
        cb_tag: str,
        assay: str,
        context_mode: str,
        min_base_quality: int,
        min_mapping_quality: int,
        max_depth: int,
        r1_left: int, r1_right: int,
        r2_left: int, r2_right: int,
    ) -> tuple[CgCounts, ChCounts]:
        if len(cb_tag) != 2 or not cb_tag.isascii() or "\0" in cb_tag:
            raise ValueError("--cb-tag must be a two-character ASCII BAM tag")
        tag = cb_tag.encode("ascii")
        if not 0 <= min_base_quality < 2**32:
            raise ValueError("--min-base-quality is outside the uint32 range")
        if not -(2**31) <= min_mapping_quality < 2**31 or max_depth >= 2**31:
            raise ValueError(
                "--min-mapping-quality or --max-depth is outside the int range"
            )
        if any(
            not -(2**63) <= trim < 2**63
            for trim in (r1_left, r1_right, r2_left, r2_right)
        ):
            raise ValueError("M-bias trim length is outside the int64 range")

        reference_start = max(0, start - 1)
        reference = sequence[reference_start : stop + 1].encode("ascii")
        options = CallOptions(
            os.fsencode(bam_path), chrom.encode(), reference, tag, start, stop,
            reference_start, len(reference), r1_left, r1_right, r2_left,
            r2_right, min_base_quality, min_mapping_quality, max_depth,
            context_mode != "ch", context_mode != "cg",
            assay in ("emseq", "cabernet", "smc"),
        )
        counts = CallCounts()
        cg_counts: CgCounts = {}
        ch_counts: ChCounts = {}
        try:
            error = self.library.dbitm_count_interval(
                ct.byref(options), ct.byref(counts)
            )
            if error is not None:
                raise RuntimeError(f"{chrom}:{start}-{stop}: {error.decode()}")
            for index in range(counts.length):
                spot = counts.spots[index]
                barcode = spot.barcode.decode()
                row_data = ct.c_ubyte * (spot.length * CALL_ROW.size)
                cg = {}
                ch = {}
                for row in CALL_ROW.iter_unpack(row_data.from_address(spot.rows)):
                    pos, meth, unmeth, context = row
                    if context == CG:
                        cg[pos] = [meth, unmeth]
                    else:
                        name, strand = CH_CONTEXTS[context]
                        ch[pos] = (meth, unmeth, name, strand)
                if cg:
                    cg_counts[barcode] = cg
                if ch:
                    ch_counts[barcode] = ch
        finally:
            self.library.dbitm_free_counts(ct.byref(counts))
        return cg_counts, ch_counts


if __name__ == "__main__":
    try:
        library_path, built = install_library()
        caller = NativeCaller()
    except (OSError, RuntimeError) as error:
        raise SystemExit(f"[dbitm] {error}") from None
    action = "Installed" if built else "Using"
    print(f"[dbitm] {action} C caller (HTSlib {caller.htslib_version}): {library_path}")
