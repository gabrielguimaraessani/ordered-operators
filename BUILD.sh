#!/bin/sh
set -eu
cd "$(dirname "$0")"
work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT
for pass in 1 2; do
    pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode -output-directory="$work" main.tex > "$work/job.txt" || { tail -38 "$work/job.txt"; exit 1; }
done
if grep -E 'Overfull|undefined references|There were undefined|multiply defined' "$work/main.log"; then exit 1; fi
cp "$work/main.pdf" main.pdf
echo 'Built main.pdf'
