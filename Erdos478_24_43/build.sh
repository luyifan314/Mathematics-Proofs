#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")"
job=Erdos478_24_43
mkdir -p build
for iteration in 1 2; do
  xelatex -no-shell-escape -file-line-error -halt-on-error -interaction=nonstopmode \
    -output-directory=build "$job.tex" > "build/compile-$iteration.log" || {
        tail -n 35 "build/compile-$iteration.log"
        exit 1
    }
done
grep -E 'Warning|Overfull|Underfull|Missing character|Output written' build/compile-2.log || true
printf 'PDF saved to build/%s.pdf\n' "$job"
