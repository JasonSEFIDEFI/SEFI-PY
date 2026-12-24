#!/usr/bin/env bash
set -euo pipefail

cd "$(dirname "$0")"
PACKAGE="$PWD"
ROOT="$(dirname "$PACKAGE")"

export PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1

sha256sum -c SHA256SUMS

WORK="$(mktemp -d)"
trap 'rm -rf -- "$WORK"' EXIT

mkdir -p "$WORK/checkpoints"

# Materialize earlier published dependencies.
for prior in "$ROOT"/qn*/checkpoints/QN???; do

    [ -d "$prior" ] || continue

    name="$(basename "$prior")"
    number="${name#QN}"

    if (( 10#$number < 91 )); then
        cp -a "$prior" "$WORK/checkpoints/"
    fi

done

cp -a "$PACKAGE/checkpoints/." "$WORK/checkpoints/"

for n in $(seq -w 091 100); do

    Q="QN$n"

    echo
    echo "Reproducing $Q..."

    cd "$WORK/checkpoints/$Q"

    rm -f verification.json

    if ! python3 verify.py > replay.log 2>&1; then
        tail -30 replay.log
        exit 1
    fi

    tail -3 replay.log

    python3 - \
        "$PACKAGE/checkpoints/$Q/verification.json" \
        verification.json "$Q" <<'PY'
import json,sys
reference=json.load(open(sys.argv[1]))
actual=json.load(open(sys.argv[2]))

assert actual["status"]=="PASS"
assert reference==actual, "REFERENCE MISMATCH: "+sys.argv[3]

print(sys.argv[3]+": exact reference JSON replay")
PY

done

echo
echo "PASS: COMPLETE QN091-QN100 REPRODUCTION"
