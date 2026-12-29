#!/bin/sh
# Build the four papers. Needs pdflatex with amsart and TikZ.
set -e
for d in papers/*/; do
  for f in "$d"*.tex; do
    case "$f" in */fig*.tex) continue;; esac
    (cd "$d" && pdflatex -interaction=nonstopmode "$(basename "$f")" >/dev/null && pdflatex -interaction=nonstopmode "$(basename "$f")" >/dev/null)
  done
done
rm -f papers/*/*.aux papers/*/*.log papers/*/*.out papers/*/*.fls papers/*/*.fdb_latexmk
echo built
