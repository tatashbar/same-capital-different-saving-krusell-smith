#!/bin/sh
set -eu
cd "$(dirname "$0")"
out=$(mktemp -d)
trap 'rm -rf "$out"' EXIT
for pass in 1 2
do
  pdflatex -halt-on-error -interaction=nonstopmode -output-directory="$out" KS_Ceiling.tex
  (cd appendices && pdflatex -halt-on-error -interaction=nonstopmode -output-directory="$out" Appendices.tex)
done
pdfseparate -f 1 -l 1 "$out/KS_Ceiling.pdf" "$out/Summary-%d.pdf"
cp "$out/KS_Ceiling.pdf" "$out/Appendices.pdf" .
cp "$out/Summary-1.pdf" KS_One_Page.pdf
