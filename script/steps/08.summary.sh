#!/usr/bin/env bash
set -euo pipefail

if (( $# < 2 || $# > 3 )); then
    echo "Usage: 08.summary.sh <assay> <raw_fastq_folder> [--dry-run]" >&2
    exit 1
fi
assay=$1
raw_path=$2
dry_run=false
if (( $# == 3 )); then
    if [[ $3 != --dry-run ]]; then
        echo "[dbitm] summary: unknown argument: $3" >&2
        exit 1
    fi
    dry_run=true
fi
case "$assay" in
    taps|taps-v2|emseq|cabernet|smc|smch) ;;
    *) echo "[dbitm] summary: unsupported assay: $assay" >&2; exit 1 ;;
esac
if [[ ! -d "$raw_path" ]]; then
    echo "[dbitm] summary: FASTQ directory not found: $raw_path" >&2
    exit 1
fi

SCRIPT_PATH=$(readlink -f "${BASH_SOURCE[0]}") || exit 1
SCRIPT_DIR=$(cd "$(dirname "$SCRIPT_PATH")" && pwd) || exit 1
REPO_DIR=${DBITM_PROJECT_ROOT:-$(cd "$SCRIPT_DIR/../.." && pwd)}
config_file=${DBITM_CONFIG:-$REPO_DIR/config/dbitm.config.sh}
if [[ ! -f "$config_file" ]]; then
    echo "[dbitm] summary: config file not found: $config_file" >&2
    exit 1
fi
source "$config_file"

raw_abs=$(realpath "$raw_path")
final_dir=$(dirname "$raw_abs")/dbitm
output_dir=$final_dir/summary
summary_script=$REPO_DIR/script/steps/python/08.summary.py
if [[ ! -f "$summary_script" ]]; then
    echo "[dbitm] summary: Python script not found: $summary_script" >&2
    exit 1
fi

minimum_mapq=${CALL_MIN_MAPPING_QUALITY}
if [[ ! "$minimum_mapq" =~ ^[0-9]+$ ]]; then
    echo "[dbitm] summary: CALL_MIN_MAPPING_QUALITY must be >= 0" >&2
    exit 1
fi

context_mode=${CALL_CONTEXT_MODE}
case "$context_mode" in
    cg|ch|both) ;;
    *) echo "[dbitm] summary: CALL_CONTEXT_MODE must be cg, ch, or both" >&2; exit 1 ;;
esac

if [[ "$assay" == smch ]]; then
    barcode_whitelist=${SMCH_BARCODE_WHITELIST:-$REPO_DIR/docs/barcodes/barcodes-smc-50.tsv}
elif [[ "$assay" == smc ]]; then
    barcode_whitelist=${SMC_BARCODE_WHITELIST:-$REPO_DIR/docs/barcodes/barcodes-smc.tsv}
else
    barcode_whitelist=${BARCODE_WHITELIST:-$REPO_DIR/docs/barcodes/barcodes50.tsv}
fi
if [[ "$barcode_whitelist" != /* ]]; then
    barcode_whitelist=$REPO_DIR/$barcode_whitelist
fi
if [[ ! -f "$barcode_whitelist" ]]; then
    echo "[dbitm] summary: barcode whitelist not found: $barcode_whitelist" >&2
    exit 1
fi
barcode_whitelist=$(realpath "$barcode_whitelist")

frame_spot_length=${SUMMARY_FRAME_SPOT_LENGTH:-50}
frame_interval=${SUMMARY_FRAME_INTERVAL:-50}
frame_pixel_length=${SUMMARY_FRAME_PIXEL_LENGTH:-0.294}
summary_jobs=$SUMMARY_THREADS
if [[ ! "$summary_jobs" =~ ^[1-9][0-9]*$ ]]; then
    echo "[dbitm] summary: SUMMARY_THREADS must be >= 1" >&2
    exit 1
fi
if [[ ! "$frame_spot_length" =~ ^[1-9][0-9]*$ ]]; then
    echo "[dbitm] summary: SUMMARY_FRAME_SPOT_LENGTH must be > 0" >&2
    exit 1
fi
if [[ ! "$frame_interval" =~ ^[0-9]+$ ]]; then
    echo "[dbitm] summary: SUMMARY_FRAME_INTERVAL must be >= 0" >&2
    exit 1
fi
if [[ -z "$frame_pixel_length" ]]; then
    echo "[dbitm] summary: SUMMARY_FRAME_PIXEL_LENGTH must be > 0" >&2
    exit 1
fi

declare -a spike_names=()
spike_declaration=$(declare -p CALL_SPIKE_IN_REFERENCES 2>/dev/null || true)
if [[ -n "$spike_declaration" ]]; then
    if [[ "$spike_declaration" != "declare -A "* ]]; then
        echo "[dbitm] summary: CALL_SPIKE_IN_REFERENCES must be an associative array" >&2
        exit 1
    fi
    declare -n spike_references=CALL_SPIKE_IN_REFERENCES
    if (( ${#spike_references[@]} > 0 )); then
        while IFS= read -r spike_name; do
            [[ -n ${spike_references[$spike_name]} ]] || continue
            if [[ ! "$spike_name" =~ ^[A-Za-z0-9][A-Za-z0-9._-]*$ ]]; then
                echo "[dbitm] summary: invalid spike-in name: $spike_name" >&2
                exit 1
            fi
            spike_names+=("$spike_name")
        done < <(printf '%s\n' "${!spike_references[@]}" | LC_ALL=C sort)
    fi
fi

declare -a summary_args=(
    --assay "$assay"
    --work-dir "$final_dir"
    --min-mapping-quality "$minimum_mapq"
    --context-mode "$context_mode"
    --barcode-whitelist "$barcode_whitelist"
    --frame-spot-length "$frame_spot_length"
    --frame-interval "$frame_interval"
    --frame-pixel-length "$frame_pixel_length"
    --jobs "$summary_jobs"
)
for spike_name in "${spike_names[@]}"; do
    summary_args+=(--spike-in-name "$spike_name")
done

echo "====== dbitm summary ======"
echo "[dbitm] assay: $assay"
echo "[dbitm] work directory: $final_dir"
echo "[dbitm] output directory: $output_dir"
echo "[dbitm] context mode: $context_mode"
echo "[dbitm] barcode whitelist: $barcode_whitelist"
echo "[dbitm] frame spot length: $frame_spot_length"
echo "[dbitm] frame interval: $frame_interval"
echo "[dbitm] frame pixel length: $frame_pixel_length"
echo "[dbitm] worker processes: $summary_jobs"
echo "[dbitm] spike-ins: ${spike_names[*]:-none}"
echo "[dbitm] config: $config_file"

if [[ "$dry_run" == true ]]; then
    pixi run --manifest-path "$REPO_DIR/pixi.toml" -e default \
        python "$summary_script" "${summary_args[@]}" \
        --output-dir "$output_dir" \
        --dry-run
    echo "[dbitm] dry-run: no files will be written"
    echo "====== dbitm summary dry-run finished ======"
    exit 0
fi

run_output=$output_dir
mkdir -p "$run_output"

pixi run --manifest-path "$REPO_DIR/pixi.toml" -e default \
    python "$summary_script" "${summary_args[@]}" \
    --output-dir "$run_output" \
    2>&1 | tee "$run_output/summary.log"

echo "[dbitm] summary result: $output_dir"
echo "====== dbitm summary finished ======"
