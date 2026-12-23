#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
ROOT="$PWD"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONHASHSEED=0 PYTHONDONTWRITEBYTECODE=1
sha256sum -c SHA256SUMS
WORK="$(mktemp -d)"
trap 'rm -rf "$WORK"' EXIT
for n in 061 062 063 064 065; do
    q="QN$n"
    mkdir "$WORK/$q"
    cp "checkpoints/$q/verify.py" "$WORK/$q/"
    echo "Reproducing $q..."
    if ! (cd "$WORK/$q" && python3 -u verify.py > replay.log 2>&1); then
        cat "$WORK/$q/replay.log"
        echo "FAIL: $q execution"; exit 1
    fi
    grep -F "PASS: $q" "$WORK/$q/replay.log"
    python3 "$ROOT/compare_replay.py" \
        "$ROOT/checkpoints/$q/verification.json" \
        "$WORK/$q/verification.json"
done
echo "PASS: COMPLETE QN061-QN065 REPRODUCTION"
