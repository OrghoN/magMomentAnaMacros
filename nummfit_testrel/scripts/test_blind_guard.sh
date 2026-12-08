#!/bin/bash
# Compile and run the blinding-guard unit test (G1c, synthetic part) with the release's compiler.
# Usage (GPVM): sl7-nova -r <TAG> -- bash scripts/test_blind_guard.sh
HERE=$(cd "$(dirname "$0")/.." && pwd)
OUT=$HERE/.build; mkdir -p "$OUT"
which g++ && g++ --version | head -1
g++ -std=c++17 -O2 -Wall -I"$HERE/NuMMFit" "$HERE/NuMMFit/test/test_blind_guard.cxx" -o "$OUT/test_blind_guard" || exit 2
time "$OUT/test_blind_guard"
