#!/usr/bin/env bash

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
DEFAULT_INPUT="output/pmagnet.h5"
DEFAULT_OUT_DIR="${SCRIPT_DIR}/out"

usage_common() {
    cat <<'EOF'
Common options:
  --input PATH    Input HDF5 file (default: output/pmagnet.h5)
  --output PATH   Output plot path
  -h, --help      Show usage
EOF
}

require_tool() {
    local tool="$1"
    if ! command -v "${tool}" >/dev/null 2>&1; then
        echo "error: required tool '${tool}' was not found in PATH" >&2
        exit 1
    fi
}

ensure_dependencies() {
    require_tool h5totxt
    require_tool gnuplot
}

ensure_input_file() {
    local input_file="$1"
    if [[ ! -f "${input_file}" ]]; then
        echo "error: input file not found: ${input_file}" >&2
        exit 1
    fi
}

make_output_parent() {
    local output_path="$1"
    mkdir -p "$(dirname "${output_path}")"
}

csv_to_matrix() {
    local input_csv="$1"
    local output_matrix="$2"
    tr ',' ' ' < "${input_csv}" > "${output_matrix}"
}

extract_scalar_matrix() {
    local input_file="$1"
    local dataset="$2"
    local step="$3"
    local plane="$4"
    local output_csv="$5"
    h5totxt -d "${dataset}" -x "${step}" -y "${plane}" "${input_file}" > "${output_csv}"
}

extract_vector_matrix() {
    local input_file="$1"
    local dataset="$2"
    local step="$3"
    local plane="$4"
    local component="$5"
    local output_csv="$6"
    h5totxt -d "${dataset}" -x "${step}" -y "${plane}" -t "${component}" "${input_file}" > "${output_csv}"
}

extract_series() {
    local input_file="$1"
    local dataset="$2"
    local output_txt="$3"
    h5totxt -d "${dataset}" "${input_file}" | tr ',' ' ' | awk 'NF { print $1 }' > "${output_txt}"
}

plot_matrix_image() {
    local matrix_file="$1"
    local output_png="$2"
    local plot_title="$3"
    local color_label="$4"

    gnuplot <<EOF
set terminal pngcairo size 1000,700
set output "${output_png}"
set title "${plot_title}"
set xlabel "x index"
set ylabel "z index"
set cblabel "${color_label}"
unset key
set view map
set size ratio -1
plot "${matrix_file}" matrix with image
EOF
}
