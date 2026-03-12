#!/usr/bin/env bash

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/_common.sh"

usage() {
    cat <<'EOF'
Plot residual norm versus simulation time.

Usage:
  plot_residual_vs_time.sh [options]

Options:
  --input PATH      Input HDF5 file (default: output/pmagnet.h5)
  --output PATH     Output PNG path
  --logy            Use logarithmic y-axis
  -h, --help        Show this help
EOF
}

input_file="${DEFAULT_INPUT}"
output_file="${DEFAULT_OUT_DIR}/residual_vs_time.png"
use_logy=0

while [[ $# -gt 0 ]]; do
    case "$1" in
        --input)
            input_file="$2"
            shift 2
            ;;
        --output)
            output_file="$2"
            shift 2
            ;;
        --logy)
            use_logy=1
            shift
            ;;
        -h|--help)
            usage
            exit 0
            ;;
        *)
            echo "error: unknown option '$1'" >&2
            usage >&2
            exit 1
            ;;
    esac
done

ensure_dependencies
ensure_input_file "${input_file}"
make_output_parent "${output_file}"

tmp_time="$(mktemp)"
tmp_residual="$(mktemp)"
tmp_data="$(mktemp)"
trap 'rm -f "${tmp_time}" "${tmp_residual}" "${tmp_data}"' EXIT

extract_series "${input_file}" "/time/values" "${tmp_time}"
extract_series "${input_file}" "/derived/residual_norm" "${tmp_residual}"
paste "${tmp_time}" "${tmp_residual}" > "${tmp_data}"

logy_cmd="unset logscale y"
if [[ "${use_logy}" -eq 1 ]]; then
    positive_count="$(awk '$2 > 0 { n += 1 } END { print n + 0 }' "${tmp_data}")"
    if [[ "${positive_count}" -gt 0 ]]; then
        logy_cmd="set logscale y"
    else
        echo "warning: residual data are non-positive; using linear y-axis instead of --logy" >&2
    fi
fi

gnuplot <<EOF
set terminal pngcairo size 1000,700
set output "${output_file}"
set title "Residual Norm vs Time"
set xlabel "time"
set ylabel "residual norm"
set grid
${logy_cmd}
plot "${tmp_data}" using 1:2 with lines linewidth 2 title "residual_norm"
EOF

echo "wrote ${output_file}"
