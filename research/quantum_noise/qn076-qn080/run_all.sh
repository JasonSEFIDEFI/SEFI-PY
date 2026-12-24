#!/usr/bin/env bash
set -euo pipefail
export LC_ALL=C OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONHASHSEED=0
PYTHON="${PYTHON:-python3}"
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)"
cd "$HERE"
sha256sum -c SHA256SUMS
"$PYTHON" -c 'import numpy; print("Replay NumPy:", numpy.__version__)'
T="$(mktemp -d)"
trap 'rm -rf "$T"' EXIT
mkdir -p "$T/checkpoints"
for n in 076 077 078 079 080; do
  q="QN$n"
  mkdir -p "$T/checkpoints/$q"
  cp "$HERE/checkpoints/$q/verify.py" "$T/checkpoints/$q/"
done
case "$(cat "$HERE/QN075_MODE.txt")" in
  PINNED) prior="$HERE/references/QN075_verification.json"; [[ -s "$prior" ]];;
  NONE) prior="$T/explicitly_absent_QN075.json";;
  *) echo 'Invalid comparison mode' >&2; exit 1;;
esac
for n in 076 077 078 079 080; do
  q="QN$n"
  echo "Reproducing $q..."
  if [[ "$q" == QN076 ]]; then
    (cd "$T/checkpoints/$q"; "$PYTHON" verify.py --qn075 "$prior") > "$T/$q.log" 2>&1 || { cat "$T/$q.log"; exit 1; }
  else
    (cd "$T/checkpoints/$q"; "$PYTHON" verify.py) > "$T/$q.log" 2>&1 || { cat "$T/$q.log"; exit 1; }
  fi
  tail -1 "$T/$q.log"
  cmp "$HERE/checkpoints/$q/verification.json" "$T/checkpoints/$q/verification.json" || {
    echo "STOP: $q reference mismatch; original preserved." >&2
    exit 1
  }
  echo "$q: exact byte-for-byte reference replay"
done
echo "PASS: COMPLETE QN076-QN080 REPRODUCTION"
