#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "$0")" && pwd)"
WORK="$(mktemp -d)"

trap 'rm -rf "$WORK"' EXIT

for number in $(seq -w 1 10); do
    checkpoint="QN0${number}"

    mkdir -p "$WORK/$checkpoint"

    cp "$ROOT/checkpoints/$checkpoint/verify.py" \
       "$WORK/$checkpoint/verify.py"

    (
        cd "$WORK/$checkpoint"
        python3 -I -B verify.py > verification.log
    )

    python3 -I - \
        "$ROOT/checkpoints/$checkpoint/verification.json" \
        "$WORK/$checkpoint/verification.json" \
        "$checkpoint" <<'PY'
import json
import sys

with open(sys.argv[1]) as f:
    expected = json.load(f)

with open(sys.argv[2]) as f:
    actual = json.load(f)

assert actual["checkpoint"] == sys.argv[3]
assert actual["status"] == "PASS"
assert expected == actual, "Reference result mismatch"

print(sys.argv[3] + ": PASS — exact reference replay")
PY

done

echo
echo "PASS: COMPLETE QN001-QN010 REPRODUCTION"
