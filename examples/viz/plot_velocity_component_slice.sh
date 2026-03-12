#!/usr/bin/env bash

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/_common.sh"

usage() {
    cat <<'EOF'
Plot one velocity component as a 2D slice.

Usage:
  plot_velocity_component_slice.sh [options]

Options:
  --input PATH       Input HDF5 file (default: output/pmagnet.h5)
  --step N           Time index (default: 0)
  --plane N          y-plane index (default: 0)
  --component N      Vector component index: 0, 1, or 2 (default: 0)
  --output PATH      Output PNG path
  -h, --help         Show this help
EOF
}

input_file="${DEFAULT_INPUT}"
step=0
plane=0
component=0
output_file="${DEFAULT_OUT_DIR}/velocity_component0_step0_y0.png"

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
        --component)
            component="$2"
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

if [[ "${component}" != "0" && "${component}" != "1" && "${component}" != "2" ]]; then
    echo "error: --component must be 0, 1, or 2" >&2
    exit 1
fi

ensure_dependencies
ensure_input_file "${input_file}"
make_output_parent "${output_file}"

tmp_csv="$(mktemp)"
tmp_matrix="$(mktemp)"
trap 'rm -f "${tmp_csv}" "${tmp_matrix}"' EXIT

extract_vector_matrix "${input_file}" "/fields/velocity" "${step}" "${plane}" "${component}" "${tmp_csv}"
csv_to_matrix "${tmp_csv}" "${tmp_matrix}"
plot_matrix_image "${tmp_matrix}" "${output_file}" "Velocity c=${component}, step=${step}, y=${plane}" "velocity"

echo "wrote ${output_file}"
