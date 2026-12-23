#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
ROOT="$PWD"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONHASHSEED=0 PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
python3 -c 'import sys; assert sys.version_info >= (3,12) and __debug__'
sha256sum -c SHA256SUMS
WORK="$(mktemp -d)"
trap 'rm -rf "$WORK"' EXIT
for n in 066 067 068 069 070; do
    q="QN$n"
    mkdir "$WORK/$q"
    cp "checkpoints/$q/verify.py" "$WORK/$q/"
    echo "Reproducing $q..."
    if ! (cd "$WORK/$q" && python3 -u verify.py > replay.log 2>&1); then
        tail -n 80 "$WORK/$q/replay.log"
        echo "FAIL: $q execution"; exit 1
    fi
    grep -E "^PASS: $q( |$)" "$WORK/$q/replay.log"
    python3 "$ROOT/compare_replay.py" "$q" \
        "$ROOT/checkpoints/$q/verification.json" \
        "$WORK/$q/verification.json"
done
echo "PASS: COMPLETE QN066-QN070 REPRODUCTION"
