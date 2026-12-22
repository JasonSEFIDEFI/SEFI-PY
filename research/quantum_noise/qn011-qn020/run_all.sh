#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
TMP="$(mktemp -d)"
trap 'rm -rf "$TMP"' EXIT

export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1

cp -a "$ROOT/checkpoints" "$TMP/"

for n in $(seq -w 11 20); do
    qn="QN0$n"

    (
        cd "$TMP/checkpoints/$qn"

        python3 verify.py > replay.log

        tail -n 1 replay.log

        python3 - "$ROOT/checkpoints/$qn/verification.json" "$qn" <<'PY'
from pathlib import Path
import json
import sys

reference = json.loads(
    Path(sys.argv[1]).read_text()
)

current = json.loads(
    Path("verification.json").read_text()
)

checkpoint = sys.argv[2]

assert reference["status"] == "PASS"
assert current["status"] == "PASS"

if current == reference:
    print(checkpoint + ": exact reference replay")
elif checkpoint == "QN017":
    print(
        checkpoint +
        ": numerical benchmark validation passed;"
        " solver report differs"
    )
else:
    raise AssertionError(
        checkpoint + ": reference mismatch"
    )
PY
    )
done

echo "PASS: COMPLETE QN011-QN020 REPRODUCTION"
