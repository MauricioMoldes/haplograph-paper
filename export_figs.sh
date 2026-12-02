#!/bin/sh
# export_figs.sh -- turn a figure SVG into a vector PDF and a 2x PNG (needs rsvg-convert: apt install librsvg2-bin)
# Usage: sh export_figs.sh fig2_overview.svg
set -eu
F=${1:?usage: sh export_figs.sh FIGURE.svg}
[ -r "$F" ] || { echo "cannot read $F" >&2; exit 1; }
command -v rsvg-convert >/dev/null 2>&1 || { echo "rsvg-convert not found (apt install librsvg2-bin)" >&2; exit 1; }
B=${F%.svg}
rsvg-convert -f pdf -o "$B.pdf" "$F"
rsvg-convert -z 2 -o "$B.png" "$F"
echo "written $B.pdf and $B.png"
