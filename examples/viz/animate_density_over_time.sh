#!/usr/bin/env bash

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/_common.sh"

usage() {
    cat <<'EOF'
Generate per-step PNG frames and an animated GIF for density.

Usage:
  animate_density_over_time.sh [options]

Options:
  --input PATH         Input HDF5 file (default: output/pmagnet.h5)
  --plane N            y-plane index (default: 0)
  --step-start N       First step index (default: 0)
  --step-end N         Last step index (default: last available step)
  --delay-ms N         Delay per frame in milliseconds (default: 120)
  --output PATH        Output GIF path
  --frame-dir PATH     Directory for generated frame PNG/data files
  -h, --help           Show this help
EOF
}

input_file="${DEFAULT_INPUT}"
plane=0
step_start=0
step_end=""
delay_ms=120
output_gif="${DEFAULT_OUT_DIR}/density_animation.gif"
frame_dir="${DEFAULT_OUT_DIR}/density_frames"

while [[ $# -gt 0 ]]; do
    case "$1" in
        --input)
            input_file="$2"
            shift 2
            ;;
        --plane)
            plane="$2"
            shift 2
            ;;
        --step-start)
            step_start="$2"
            shift 2
            ;;
        --step-end)
            step_end="$2"
            shift 2
            ;;
        --delay-ms)
            delay_ms="$2"
            shift 2
            ;;
        --output)
            output_gif="$2"
            shift 2
            ;;
        --frame-dir)
            frame_dir="$2"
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
make_output_parent "${output_gif}"
mkdir -p "${frame_dir}"

if [[ -z "${step_end}" ]]; then
    step_count="$(h5totxt -d /time/steps "${input_file}" | awk 'NF { count += 1 } END { print count + 0 }')"
    if [[ "${step_count}" -le 0 ]]; then
        echo "error: /time/steps is empty in ${input_file}" >&2
        exit 1
    fi
    step_end="$((step_count - 1))"
fi

if [[ "${step_end}" -lt "${step_start}" ]]; then
    echo "error: --step-end must be >= --step-start" >&2
    exit 1
fi

delay_cs="$(((delay_ms + 5) / 10))"
if [[ "${delay_cs}" -lt 1 ]]; then
    delay_cs=1
fi

for ((step = step_start; step <= step_end; ++step)); do
    csv_file="${frame_dir}/density_step_${step}.csv"
    matrix_file="${frame_dir}/density_step_${step}.dat"
    png_file="${frame_dir}/density_step_${step}.png"

    extract_scalar_matrix "${input_file}" "/fields/density" "${step}" "${plane}" "${csv_file}"
    csv_to_matrix "${csv_file}" "${matrix_file}"
    plot_matrix_image "${matrix_file}" "${png_file}" "Density step=${step}, y=${plane}" "density"
done

gnuplot <<EOF
set terminal gif animate delay ${delay_cs} size 1000,700
set output "${output_gif}"
set xlabel "x index"
set ylabel "z index"
set cblabel "density"
unset key
set view map
set size ratio -1
do for [i=${step_start}:${step_end}] {
    set title sprintf("Density step=%d, y=${plane}", i)
    plot sprintf("${frame_dir}/density_step_%d.dat", i) matrix with image
}
EOF

echo "wrote ${output_gif}"
echo "frames in ${frame_dir}"
