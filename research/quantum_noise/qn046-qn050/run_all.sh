#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "$0")" && pwd)"

export PYTHONHASHSEED=0
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1

cd "$ROOT"

echo "Verifying publication checksums..."
sha256sum -c SHA256SUMS

REPLAY="$(mktemp -d)"
trap 'rm -rf "$REPLAY"' EXIT

echo
echo "Preparing isolated checkpoint sources..."

for N in 046 047 048 049 050; do

    QN="QN$N"

    mkdir -p "$REPLAY/checkpoints/$QN"

    cp \
        "$ROOT/checkpoints/$QN/verify.py" \
        "$REPLAY/checkpoints/$QN/"

done

echo
echo "Beginning isolated computational replay..."

for N in 046 047 048 049 050; do

    QN="QN$N"

    echo
    echo "Reproducing $QN..."

    cd "$REPLAY/checkpoints/$QN"

    python3 -B verify.py > replay.log

    tail -n 3 replay.log

    python3 - "$ROOT/checkpoints/$QN" \
        "$REPLAY/checkpoints/$QN" "$QN" <<'PY'
import json
import sys
from pathlib import Path

reference_dir = Path(sys.argv[1])
replay_dir = Path(sys.argv[2])
checkpoint = sys.argv[3]

reference = reference_dir / "verification.json"
generated = replay_dir / "verification.json"

assert generated.exists(), (
    f"{checkpoint}: verification.json not regenerated"
)

original = json.loads(reference.read_text())
reproduced = json.loads(generated.read_text())

assert original["checkpoint"] == checkpoint
assert reproduced["checkpoint"] == checkpoint
assert original["status"] == "PASS"
assert reproduced["status"] == "PASS"

def canonical(value):
    return json.dumps(
        value,
        sort_keys=True,
        separators=(",", ":"),
        allow_nan=False
    )

assert canonical(original) == canonical(reproduced), (
    f"{checkpoint}: verification report mismatch"
)

print(f"{checkpoint}: exact reference JSON replay")

for artifact in sorted(reference_dir.glob("*.json")):

    if artifact.name == "verification.json":
        continue

    if artifact.name in (
        "benchmark_results.json",
        "timings.json"
    ):
        print(
            f"{checkpoint}: timing artifact preserved, "
            "not required to match"
        )
        continue

    regenerated = replay_dir / artifact.name

    assert regenerated.exists(), (
        f"{checkpoint}: missing replay artifact {artifact.name}"
    )

    assert canonical(
        json.loads(artifact.read_text())
    ) == canonical(
        json.loads(regenerated.read_text())
    ), f"{checkpoint}: artifact mismatch {artifact.name}"

    print(f"{checkpoint}: artifact replay {artifact.name}")
PY

done

echo
echo "PASS: COMPLETE QN046-QN050 REPRODUCTION"
