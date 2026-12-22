from fractions import Fraction as Q
from pathlib import Path
from tempfile import TemporaryDirectory
from contextlib import redirect_stdout

import io
import json
import math
import runpy
import shutil
import time
import numpy as np


ROOT = Path(__file__).resolve().parent
TARGET = Q(1,10**9)

# Reuse QN021 without modifying its source or results.
with TemporaryDirectory() as tmp:
    source = ROOT.parent/"QN021"/"verify.py"
    isolated = Path(tmp)/"verify.py"

    shutil.copy2(source,isolated)

    with redirect_stdout(io.StringIO()):
        api = runpy.run_path(str(isolated))

mul = api["mul"]
conj = api["conj"]
sub = api["sub"]
scale = api["scale"]
phase = api["phase"]
ascomplex = api["ascomplex"]

fidelity_bounds = api["fidelity_bounds"]
certificate = api["certificate"]

ONE = api["ONE"]
S = api["S"]

HIDDEN_W = tuple(api["W"])


def norm_squared(z):
    return z[0]*z[0]+z[1]*z[1]


def gram(a,b,w):
    terms = [
        scale(mul(x,conj(y)),weight)
        for x,y,weight in zip(a,b,w)
    ]

    return tuple(
        sum(z[c] for z in terms)
        for c in (0,1)
    )


class ObservationOracle:
    def __init__(self,hidden_rows):
        self.hidden_rows = hidden_rows
        self.cache = {}

    def __call__(self,i,j):
        if i == j:
            return ONE

        if i > j:
            return conj(self(j,i))

        key = (i,j)

        if key not in self.cache:
            self.cache[key] = gram(
                self.hidden_rows[i],
                self.hidden_rows[j],
                HIDDEN_W
            )

        return self.cache[key]

    @property
    def count(self):
        return len(self.cache)


def reconstruct(d,observe,max_anchors):
    rows = [[] for _ in range(d)]
    residual = [Q(1)]*d

    weights = []
    anchors = []

    while True:
        pivot = max(
            range(d),
            key=residual.__getitem__
        )

        w = residual[pivot]

        if w == 0:
            return {
                "status":"EXACT",
                "rows":rows,
                "weights":weights,
                "anchors":anchors,
                "residual":residual
            }

        if len(anchors) >= max_anchors:
            return {
                "status":"INCOMPLETE",
                "rows":rows,
                "weights":weights,
                "anchors":anchors,
                "residual":residual
            }

        column = []

        for i in range(d):
            observed = observe(i,pivot)

            previous = gram(
                rows[i],
                rows[pivot],
                weights
            )

            z = scale(
                sub(observed,previous),
                1/w
            )

            column.append(z)

        assert column[pivot] == ONE

        for i,z in enumerate(column):
            rows[i].append(z)

            residual[i] -= w*norm_squared(z)

            if residual[i] < 0:
                raise ValueError(
                    "Observations inconsistent with PSD model"
                )

        weights.append(w)
        anchors.append(pivot)

        assert residual[pivot] == 0


def propose(rows,weights):
    d = len(rows)

    Z = np.array([
        [ascomplex(z) for z in row]
        for row in rows
    ])

    w = np.array([
        float(x) for x in weights
    ])

    # Normalize the first anchor feature.
    p = np.array([
        z/abs(z) if abs(z) else 1+0j
        for z in Z[:,0]
    ])

    s = Z.conj().T @ p

    for sweep in range(1,41):
        change = 0.0

        for i in range(d):
            h = np.dot(Z[i]*w,s)-p[i]

            if abs(h):
                candidate = h/abs(h)

                delta = candidate-p[i]

                change = max(
                    change,abs(delta)
                )

                s += Z[i].conj()*delta
                p[i] = candidate

        if change < 1e-12:
            break

    p = [phase(z) for z in p]

    v = np.array([
        ascomplex(z) for z in p
    ])

    y0 = np.real(
        v.conj()*(Z@(w*(Z.conj().T@v)))
    )

    y = [
        Q(
            math.ceil(
                S*(x+float(TARGET)*d/4)
            ),
            S
        )
        for x in y0
    ]

    return p,y,sweep


def certified_recovery(rows,weights):
    d = len(rows)

    # Install the recovered weights in the reused
    # certificate functions' private module namespace.
    certificate.__globals__["W"] = tuple(weights)
    fidelity_bounds.__globals__["W"] = tuple(weights)

    p,y,sweeps = propose(rows,weights)

    assert all(
        norm_squared(z) == 1 for z in p
    )

    lo,hi = fidelity_bounds(rows,p)

    if not certificate(rows,y):
        return {
            "status":"FALLBACK_REQUIRED",
            "reason":"Dual certificate unavailable"
        }

    upper = sum(y)/d**2

    gap = upper-lo

    assert gap >= 0

    if gap > TARGET:
        return {
            "status":"FALLBACK_REQUIRED",
            "reason":"Requested gap not certified"
        }

    return {
        "status":"CERTIFIED",
        "sweeps":sweeps,
        "recovery_fidelity_lower":float(lo),
        "global_optimum_upper":float(upper),
        "optimality_gap_upper":float(gap),
        "optimality_gap_exact":str(gap)
    }


def test(d,expected_rank):
    hidden = api["samples"](d)

    if expected_rank == 1:
        hidden = [
            (row[0],row[0],row[0])
            for row in hidden
        ]

    elif expected_rank == 2:
        hidden = [
            (row[0],row[1],row[1])
            for row in hidden
        ]

    oracle = ObservationOracle(hidden)

    start = time.perf_counter()

    # The expected rank is deliberately not passed.
    reconstructed = reconstruct(
        d,oracle,max_anchors=6
    )

    reconstruction_seconds = (
        time.perf_counter()-start
    )

    assert reconstructed["status"] == "EXACT"

    rows = reconstructed["rows"]
    weights = reconstructed["weights"]
    rank = len(weights)

    assert rank == expected_rank

    assert all(
        x == 0
        for x in reconstructed["residual"]
    )

    expected_queries = (
        rank*d-rank*(rank+1)//2
    )

    assert oracle.count == expected_queries

    # Every recovered diagonal is exactly one.
    assert all(
        gram(row,row,weights) == ONE
        for row in rows
    )

    dense_crosscheck = False

    if d <= 16:
        for i in range(d):
            for j in range(d):
                assert gram(
                    rows[i],rows[j],weights
                ) == gram(
                    hidden[i],hidden[j],HIDDEN_W
                )

        dense_crosscheck = True

    start = time.perf_counter()

    recovered = certified_recovery(
        rows,weights
    )

    recovery_seconds = (
        time.perf_counter()-start
    )

    assert recovered["status"] == "CERTIFIED",recovered

    full_entries = d*(d-1)//2

    report = {
        "dimension":d,
        "discovered_environment_rank":rank,
        "selected_anchors":reconstructed["anchors"],
        "exact_zero_residual":True,
        "observed_coherence_entries":oracle.count,
        "full_coherence_entries":full_entries,
        "entry_reduction_factor":full_entries/oracle.count,
        "dense_reconstruction_crosscheck":dense_crosscheck,
        "recovery":recovered
    }

    timing = {
        "reconstruction_seconds":reconstruction_seconds,
        "recovery_seconds":recovery_seconds
    }

    return report,timing


results = {}
timings = {}

for d,rank in (
    (16,1),
    (16,2),
    (16,3),
    (256,3),
    (4096,3)
):
    key = f"d{d}_rank{rank}"

    results[key],timings[key] = test(d,rank)


# Negative control: insufficient anchor budget.
hidden = api["samples"](16)
oracle = ObservationOracle(hidden)

incomplete = reconstruct(
    16,oracle,max_anchors=2
)

assert incomplete["status"] == "INCOMPLETE"
assert any(x > 0 for x in incomplete["residual"])

results["insufficient_observations_control"] = {
    "status":"FALLBACK_REQUIRED",
    "reason":"Nonzero residual remains",
    "anchors":len(incomplete["anchors"])
}


# Negative control: impossible coherence measurement.
def invalid_observation(i,j):
    if i == j:
        return ONE

    return (Q(2),Q(0))


try:
    reconstruct(
        3,invalid_observation,max_anchors=3
    )

except ValueError:
    results["inconsistent_data_control"] = {
        "status":"REJECTED"
    }

else:
    raise AssertionError(
        "Invalid coherence accepted"
    )


report = {
    "checkpoint":"QN022",
    "status":"PASS",
    "results":results
}

(ROOT/"verification.json").write_text(
    json.dumps(report,indent=2)+"\n"
)

(ROOT/"benchmark_results.json").write_text(
    json.dumps(timings,indent=2)+"\n"
)

print(json.dumps(report,indent=2))
print(json.dumps(timings,indent=2))

print(
    "\nPASS: QN022 — Rank-adaptive "
    "environmental reconstruction"
)
