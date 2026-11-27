#!/usr/bin/env bash
set -euo pipefail

fail() {
    echo "[dbitm] ncnn: $*" >&2
    exit 1
}

if (( $# < 2 || $# > 3 )); then
    echo "Usage: ncnn.sh <assay> <barcode_dir> [--dry-run]" >&2
    exit 1
fi

assay=$1
barcode_dir=$2
dry_run=false
if (( $# == 3 )); then
    [[ "$3" == --dry-run ]] || fail "unknown argument: $3"
    dry_run=true
fi

case "$assay" in
    taps|taps-v2|emseq|cabernet) input_kind=R1.spike-in ;;
    smch) input_kind=discarded.genomic ;;
    *) fail "assay must be taps, taps-v2, emseq, cabernet or smch" ;;
esac

[[ -d "$barcode_dir" ]] || fail "barcode directory not found: $barcode_dir"
barcode_dir=$(realpath -- "$barcode_dir")
output_dir=$(dirname -- "$barcode_dir")/ncnn
output_file=$output_dir/ncnn.tsv
if [[ -e "$output_file" || -L "$output_file" ]]; then
    fail "output already exists: $output_file"
fi
shopt -s nullglob
input_files=()
for path in "$barcode_dir"/*."$input_kind".fastq{,.gz}; do
    [[ -f "$path" ]] && input_files+=("$path")
done
(( ${#input_files[@]} > 0 )) ||
    fail "no *.$input_kind.fastq or *.$input_kind.fastq.gz files in $barcode_dir"

SCRIPT_PATH=$(readlink -f "${BASH_SOURCE[0]}") || exit 1
SCRIPT_DIR=$(cd "$(dirname "$SCRIPT_PATH")" && pwd) || exit 1
REPO_DIR=${DBITM_PROJECT_ROOT:-$(cd "$SCRIPT_DIR/../.." && pwd)}
motif_script=$SCRIPT_DIR/python/find_ncnn_motif.py
[[ -f "$motif_script" ]] || fail "Python script not found: $motif_script"

motif_command=(
    pixi run --manifest-path "$REPO_DIR/pixi.toml" -e default
    python -B -u "$motif_script" "${input_files[@]}"
)
if [[ "$dry_run" == true ]]; then
    printf '[dbitm] ncnn: planned command:'
    printf ' %q' "${motif_command[@]}"
    printf ' > %q\n' "$output_file"
    exit 0
fi

mkdir -p -- "$output_dir"
temp_output=$(mktemp "$output_dir/.ncnn.XXXXXX.tmp")
trap 'rm -f -- "$temp_output"' EXIT
"${motif_command[@]}" > "$temp_output"
mv -nT -- "$temp_output" "$output_file"
if [[ -e "$temp_output" ]]; then
    fail "output already exists: $output_file"
fi
echo "[dbitm] ncnn: saved $output_file" >&2
cat -- "$output_file"
