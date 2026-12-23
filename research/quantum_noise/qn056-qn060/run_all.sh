#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

cd "$ROOT"

echo "Verifying publication checksums..."

sha256sum -c SHA256SUMS

WORK=$(mktemp -d)

trap 'rm -rf "$WORK"' EXIT

for N in $(seq 56 60); do

    printf -v Q 'QN%03d' "$N"

    mkdir "$WORK/$Q"

    cp "$ROOT/checkpoints/$Q/verify.py" \
       "$WORK/$Q/"

    echo
    echo "Reproducing $Q..."

    (
        cd "$WORK/$Q"

        python3 -I -u verify.py > replay.log 2>&1 || {
            cat replay.log
            exit 1
        }

        tail -1 replay.log
    )

    python3 -I "$ROOT/compare_replay.py" \
        "$ROOT/checkpoints/$Q/verification.json" \
        "$WORK/$Q/verification.json"

done

echo
echo "PASS: COMPLETE QN056-QN060 REPRODUCTION"
