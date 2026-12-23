#!/usr/bin/env bash
set -Eeuo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONHASHSEED=0
PYTHON="${PYTHON:-python3}"
root="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
cd "$root"
echo "Verifying publication checksums..."
sha256sum -c SHA256SUMS
"$PYTHON" - <<'PY'
import sys,numpy
assert sys.version_info[:2]==(3,12)
print("Python",sys.version.split()[0],"NumPy",numpy.__version__)
PY
tmp="$(mktemp -d "${TMPDIR:-/tmp}/qn071-075-replay.XXXXXXXX")"
cleanup() {
    status=$?
    if ((status == 0)); then rm -rf -- "$tmp"
    else printf '\nReplay diagnostics preserved at %s\n' "$tmp" >&2; fi
}
trap cleanup EXIT
qns=(QN071 QN072 QN073 QN074 QN075)
for q in "${qns[@]}"; do
    mkdir -p "$tmp/checkpoints/$q"
    cp -- "$root/checkpoints/$q/verify.py" "$tmp/checkpoints/$q/"
done
echo "Beginning isolated computational replay..."
for q in "${qns[@]}"; do
    echo "Reproducing $q..."
    (
      cd "$tmp/checkpoints/$q"
      case "$q" in
        QN074) "$PYTHON" -u verify.py --qn073 ../QN073/verification.json ;;
        QN075) "$PYTHON" -u verify.py --qn074 ../QN074/verification.json ;;
        *)     "$PYTHON" -u verify.py ;;
      esac
    ) > "$tmp/$q.log" 2>&1 || { tail -60 "$tmp/$q.log" >&2; exit 1; }
    tail -2 "$tmp/$q.log"
    "$PYTHON" "$root/compare_replay.py" "$root/checkpoints/$q/verification.json" "$tmp/checkpoints/$q/verification.json" "$q"
done
echo "PASS: COMPLETE QN071-QN075 REPRODUCTION"
