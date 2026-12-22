#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

TMP="$(mktemp -d)"
trap 'rm -rf "$TMP"' EXIT

export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1

cd "$ROOT"

sha256sum -c SHA256SUMS

cp -a "$ROOT/checkpoints" "$TMP/"

echo
echo "PHASE 1: AUDIT FROZEN CERTIFICATES"

(
    cd "$TMP/checkpoints/QN030"
    python3 -B verify.py
)

cmp \
    "$ROOT/checkpoints/QN030/verification.json" \
    "$TMP/checkpoints/QN030/verification.json"

echo
echo "PHASE 2: FRESH COMPUTATIONAL REPLAY"

for n in $(seq 26 29); do

    QN="QN0$n"

    (
        cd "$TMP/checkpoints/$QN"

        rm -f verification.json \
            benchmark_results.json \
            phase_schedules.json

        if ! python3 -B verify.py > replay.log 2>&1; then
            cat replay.log
            exit 1
        fi

        tail -n 1 replay.log

        python3 -B "$ROOT/compare_replay.py" \
            "$ROOT/checkpoints/$QN/verification.json" \
            verification.json
    )

done

echo
echo "PHASE 3: AUDIT NEWLY GENERATED CERTIFICATES"

(
    cd "$TMP/checkpoints/QN030"

    python3 -B verify.py
)

cmp \
    "$ROOT/checkpoints/QN030/verification.json" \
    "$TMP/checkpoints/QN030/verification.json"

echo
echo "PASS: COMPLETE QN026-QN030 REPRODUCTION"
