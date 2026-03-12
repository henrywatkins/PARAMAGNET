#!/usr/bin/env bash

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/_common.sh"

usage() {
    cat <<'EOF'
Plot a 2D laser-intensity slice from pmagnet HDF5 output.

Usage:
  plot_laser_intensity_slice.sh [options]

Options:
  --input PATH      Input HDF5 file (default: output/pmagnet.h5)
  --step N          Time index (default: 0)
  --plane N         y-plane index (default: 0)
  --output PATH     Output PNG path
  -h, --help        Show this help
EOF
}

input_file="${DEFAULT_INPUT}"
step=0
plane=0
output_file="${DEFAULT_OUT_DIR}/laser_intensity_step0_y0.png"

while [[ $# -gt 0 ]]; do
    case "$1" in
        --input)
            input_file="$2"
            shift 2
            ;;
        --step)
            step="$2"
            shift 2
            ;;
        --plane)
            plane="$2"
            shift 2
            ;;
        --output)
            output_file="$2"
            shift 2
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

tmp_csv="$(mktemp)"
tmp_matrix="$(mktemp)"
trap 'rm -f "${tmp_csv}" "${tmp_matrix}"' EXIT

extract_scalar_matrix "${input_file}" "/fields/laser_intensity" "${step}" "${plane}" "${tmp_csv}"
csv_to_matrix "${tmp_csv}" "${tmp_matrix}"
plot_matrix_image "${tmp_matrix}" "${output_file}" "Laser Intensity step=${step}, y=${plane}" "laser_intensity"

echo "wrote ${output_file}"
