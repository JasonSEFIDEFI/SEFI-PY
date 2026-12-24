#!/usr/bin/env bash
set -euo pipefail
export LC_ALL=C OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONHASHSEED=0
PYTHON="${PYTHON:-python3}"
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)"
cd "$HERE"
sha256sum -c SHA256SUMS
"$PYTHON" -c 'import numpy; print("Replay NumPy:",numpy.__version__)'
T="$(mktemp -d)"
trap 'rm -rf "$T"' EXIT
for n in {081..090}; do
  q="QN$n"; mkdir -p "$T/checkpoints/$q"
  cp "$HERE/checkpoints/$q/verify.py" "$T/checkpoints/$q/"
done
for n in {081..090}; do
  q="QN$n"
  echo "Reproducing $q..."
  (cd "$T/checkpoints/$q"; "$PYTHON" verify.py) > "$T/$q.log" 2>&1 || { cat "$T/$q.log"; exit 1; }
  tail -1 "$T/$q.log"
  cmp "$HERE/checkpoints/$q/verification.json" "$T/checkpoints/$q/verification.json" || {
    echo "STOP: $q reference mismatch; original preserved." >&2
    exit 1
  }
  echo "$q: exact byte-for-byte reference replay"
done
echo 'PASS: COMPLETE QN081-QN090 REPRODUCTION'
