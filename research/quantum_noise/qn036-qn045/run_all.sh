#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
TMP="$(mktemp -d)"

trap 'rm -rf "$TMP"' EXIT

export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export PYTHONHASHSEED=0
export PYTHONDONTWRITEBYTECODE=1

cd "$ROOT"

echo "Verifying publication checksums..."

sha256sum -c SHA256SUMS

mkdir -p "$TMP/checkpoints"

# Restore previously published checkpoint dependencies.

for milestone in \
    qn001-qn010 \
    qn011-qn020 \
    qn021-qn025 \
    qn026-qn030 \
    qn031-qn035
do

    OLD="$ROOT/../$milestone/checkpoints"

    test -d "$OLD" || {
        echo "MISSING DEPENDENCY: $OLD"
        exit 1
    }

    cp -a "$OLD/." "$TMP/checkpoints/"

done

cp -a "$ROOT/checkpoints/." "$TMP/checkpoints/"

echo
echo "Beginning isolated computational replay..."

for n in $(seq 36 45); do

    QN="QN0$n"

    echo
    echo "Reproducing $QN..."

    (
        cd "$TMP/checkpoints/$QN"

        # Require a freshly generated report.
        rm -f verification.json

        python3 -B verify.py > replay.log 2>&1 || {
            cat replay.log
            exit 1
        }

        test -s verification.json

        tail -n 2 replay.log

        python3 - \
            "$ROOT/checkpoints/$QN/verification.json" \
            verification.json \
            "$QN" <<'PY'
import json
import sys
import difflib

reference_path, actual_path, checkpoint = sys.argv[1:]

with open(reference_path) as f:
    reference = json.load(f)

with open(actual_path) as f:
    actual = json.load(f)

assert actual["checkpoint"] == checkpoint
assert actual["status"] == "PASS"

a = json.dumps(reference, sort_keys=True, indent=2)
b = json.dumps(actual, sort_keys=True, indent=2)

if a != b:

    print("REVIEW: regenerated report differs from reference")

    delta = difflib.unified_diff(
        a.splitlines(),
        b.splitlines(),
        fromfile="reference",
        tofile="reproduced"
    )

    for i, line in enumerate(delta):
        if i >= 80:
            break
        print(line)

    raise SystemExit(1)

print(checkpoint + ": exact reference JSON replay")
PY
    )

done

echo
echo "PASS: COMPLETE QN036-QN045 REPRODUCTION"
