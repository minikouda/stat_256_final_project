#!/bin/sh
set -eu
cd "$(dirname "$0")"
pandoc -f markdown+tex_math_single_backslash-tex_math_dollars report.md --pdf-engine=xelatex -o What_Later_Adopters_Add_to_Matrix_Completion.pdf
