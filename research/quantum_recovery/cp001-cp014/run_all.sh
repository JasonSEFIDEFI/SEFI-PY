#!/usr/bin/env bash

set -euo pipefail

ROOT="$(cd "$(dirname "$0")" && pwd)"

OUT="${1:-$(mktemp -d)}"

mkdir -p "$OUT/checkpoints" "$OUT/logs"

OUT="$(cd "$OUT" && pwd)"

export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export SYMPY_GROUND_TYPES=python

for D in "$ROOT"/checkpoints/CP*
do

    NAME="$(basename "$D")"

    mkdir -p "$OUT/checkpoints/$NAME"

    cp "$D/verify.py" \
        "$OUT/checkpoints/$NAME/"

    echo "===== REPLAY $NAME ====="

    python "$OUT/checkpoints/$NAME/verify.py" \
        2>&1 | tee "$OUT/logs/$NAME.log"

    grep -q "PASS:" "$OUT/logs/$NAME.log"

done

python "$ROOT/audit_cp001_cp008.py" \
    "$OUT/checkpoints" \
    | tee "$OUT/logs/CP009-audit.log"

python - "$OUT/checkpoints" <<'PY'
import json,sys
from pathlib import Path

root=Path(sys.argv[1])

def read(name):
    return json.loads(
        (root/name/"verification.json").read_text()
    )

a=read("CP011-continuous-upper")
b=read("CP012-generalized-recovery")
c=read("CP013-certified-gap")
d=read("CP014-robust-high-fidelity")

assert a["bracket_width"]<0.001
assert b["F_CPTP_numeric"]>0.52
assert c["gap_lower_numeric"]>0.001
assert d["certified_CPTP_lower_over_range"]>0.52
assert d["certified_gap_lower_over_range"]>0.001
assert d["all_final_cycle_targets_met"]

print("PASS: all final research targets reproduced.")
PY

echo "PASS: COMPLETE CP001-CP014 REPRODUCTION"
echo "Results saved to: $OUT"
