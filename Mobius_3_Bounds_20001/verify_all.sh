#!/usr/bin/env bash
# Verify both results from the fixed integer input. No search step is required.
set -euo pipefail
cd -- "$(dirname -- "$0")"
sha256sum -c SHA256SUMS
tmp="$(mktemp -d)"
trap 'rm -rf -- "$tmp"' EXIT
cxx="${CXX:-g++}"
"$cxx" -std=c++17 -O3 upper/verify.cpp -lgmpxx -lgmp -o "$tmp/upper"
xz -dc upper/parameters.csv.xz | "$tmp/upper" | tee "$tmp/upper.log"
diff -u upper/check_output.txt "$tmp/upper.log"
"$cxx" -std=c++17 -O3 -fopenmp lower/verify.cpp -o "$tmp/lower"
OMP_NUM_THREADS="${OMP_NUM_THREADS:-7}" "$tmp/lower" > "$tmp/lower.log"
diff -u lower/check_output.txt "$tmp/lower.log"
tail -n 3 "$tmp/lower.log"
printf '%s\n' 'PASS: both verification logs match.'
