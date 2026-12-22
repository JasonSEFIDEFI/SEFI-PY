#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

TMP="$(mktemp -d)"
trap 'rm -rf "$TMP"' EXIT

export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1

cp -a "$ROOT/checkpoints" "$TMP/"

for n in $(seq 21 25); do
    qn="QN0$n"

    (
        cd "$TMP/checkpoints/$qn"

        rm -f verification.json benchmark_results.json

        python3 verify.py > replay.log

        tail -n 1 replay.log

        python3 - "$ROOT/checkpoints/$qn/verification.json" <<'PY'
import json
import sys

from pathlib import Path
from fractions import Fraction as Q

old = json.loads(Path(sys.argv[1]).read_text())
new = json.loads(Path("verification.json").read_text())

assert old["checkpoint"] == new["checkpoint"]
assert new["status"] == "PASS"

qn = new["checkpoint"]

a = old["results"]
b = new["results"]

assert set(a) == set(b)

def close(x,y,tol=1e-7):
    assert abs(x-y) <= tol,(x,y)

for key in b:
    x,y = a[key],b[key]

    if qn == "QN021" and key.isdigit():
        assert y["dual_psd_certified"]
        assert y["exact_environment_rank"] == 3
        assert y["distinct_relative_signatures"] == int(key)
        assert Q(y["gap_exact"]) <= Q(1,10**9)

        close(
            x["recovery_fidelity_lower"],
            y["recovery_fidelity_lower"]
        )

    elif qn == "QN022" and key.startswith("d"):
        assert y["exact_zero_residual"]

        assert (
            x["discovered_environment_rank"]
            == y["discovered_environment_rank"]
        )

        assert (
            x["observed_coherence_entries"]
            == y["observed_coherence_entries"]
        )

        assert y["recovery"]["status"] == "CERTIFIED"

        assert Q(
            y["recovery"]["optimality_gap_exact"]
        ) <= Q(1,10**9)

        close(
            x["recovery"]["recovery_fidelity_lower"],
            y["recovery"]["recovery_fidelity_lower"]
        )

    elif qn == "QN023":
        assert y["status"] == x["status"]

        if y["status"] == "CERTIFIED":
            assert Q(y["gap_exact"]) <= Q(1,100)

            close(
                x["fidelity_lower"],
                y["fidelity_lower"]
            )

    elif qn == "QN024" and key.isdigit():
        assert len(x) == len(y)

        for previous,current in zip(x,y):
            assert (
                previous["cycles"] == current["cycles"]
            )

            assert current["gap"] <= 1e-10

            close(
                previous["horizon_fidelity"],
                current["horizon_fidelity"]
            )

            if current["cycles"] >= 8:
                assert current["advantage_over_all_certified"]
                assert current["certified_advantage_lower"] > 0

    elif qn == "QN025":
        assert y["six_state_crosscheck"]

        assert x["gates"] == y["gates"]
        assert x["dephasing_factor"] == y["dephasing_factor"]

        if x["robust_improvement_certified"]:
            assert y["robust_improvement_certified"]

            assert Q(y["exact_improvement_lower"]) > 0

            # Require at least 90 percent of the
            # reference demonstrated nominal gain.
            assert (
                y["entanglement_fidelity_improvement"]
                >= 0.9*x["entanglement_fidelity_improvement"]
            )

        else:
            assert Q(y["exact_improvement_lower"]) == 0

    else:
        # Negative controls and exact special cases.
        assert x == y,(qn,key,x,y)

if old == new:
    print(qn + ": EXACT REFERENCE REPLAY")
else:
    print(qn + ": CERTIFIED QUANTITATIVE REPLAY")
PY
    )
done

echo "PASS: COMPLETE QN021-QN025 REPRODUCTION"
