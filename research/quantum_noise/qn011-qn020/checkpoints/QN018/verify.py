from fractions import Fraction as Q
from pathlib import Path
from tempfile import TemporaryDirectory
from contextlib import redirect_stdout
from time import perf_counter
import runpy
import io
import os
import json

ROOT = Path(__file__).resolve().parent
cwd = os.getcwd()

# Reuse the verified rational phase machinery.
with TemporaryDirectory() as tmp:
    try:
        os.chdir(tmp)

        with redirect_stdout(io.StringIO()):
            qn016 = runpy.run_path(
                str(ROOT.parent/"QN016"/"verify.py")
            )
    finally:
        os.chdir(cwd)

mul = qn016["mul"]
conj = qn016["conj"]
scale = qn016["scale"]
csum = qn016["csum"]
rational_phase = qn016["rational_phase"]
adaptive = qn016["adaptive_recovery"]
full_certificate = qn016["certificate"]

ONE = (Q(1),Q(0))
I = (Q(0),Q(1))
NEG = (Q(-1),Q(0))
NI = (Q(0),Q(-1))

TARGET = Q(1,10**12)

# Six distinct physical disturbance signatures.
signatures = [
    (ONE,ONE),
    (I,ONE),
    (NEG,ONE),
    (ONE,I),
    (ONE,NEG),
    (I,NI)
]

# Positive weighted outer products:
# a valid random-unitary Schur channel.
G = [
    [
        csum([
            scale(ONE,Q(4,5)),
            scale(mul(a,conj(c)),Q(1,10)),
            scale(mul(b,conj(d)),Q(1,10))
        ])
        for c,d in signatures
    ]
    for a,b in signatures
]

assert len(signatures) == 6
assert all(G[i][i] == ONE for i in range(6))

def weighted_certificate(G,m,p):
    k = len(m)
    d = sum(m)

    H = [
        [
            mul(mul(conj(p[i]),G[i][j]),p[j])
            for j in range(k)
        ]
        for i in range(k)
    ]

    F = sum(
        m[i]*m[j]*H[i][j][0]
        for i in range(k)
        for j in range(k)
    ) / Q(d*d)

    a = min(
        H[i][j][0]
        for i in range(k)
        for j in range(k)
        if i != j
    )

    beta = max(
        sum(m[j]*abs(H[i][j][1]) for j in range(k))
        for i in range(k)
    )

    g = d*a-beta

    if g <= 0:
        return F,None

    residual = sum(
        m[i]*sum(
            m[j]*H[i][j][1]
            for j in range(k)
        )**2
        for i in range(k)
    )

    return F,residual/(d*d*g)

def compressed_recovery(G,m):
    k = len(m)
    p = [ONE]*k

    F,gap = weighted_certificate(G,m,p)

    assert gap is not None

    for sweep in range(1,33):
        for i in range(k):
            h = csum(
                scale(mul(G[i][j],p[j]),m[j])
                for j in range(k)
                if j != i
            )

            candidate = rational_phase(h)

            if mul(conj(candidate),h)[0] > mul(conj(p[i]),h)[0]:
                p[i] = candidate

        F_new,gap = weighted_certificate(G,m,p)

        assert F_new >= F

        F = F_new

        if gap is not None and gap <= TARGET:
            break

    assert gap is not None
    assert gap <= TARGET

    return F,gap,p,sweep

results = []
timings = []

for d in (12,24,48,96,1024,4096):
    labels = [i % 6 for i in range(d)]

    multiplicities = [
        labels.count(g) for g in range(6)
    ]

    assert sum(multiplicities) == d

    start = perf_counter()

    F,gap,p,sweeps = compressed_recovery(
        G,multiplicities
    )

    elapsed = perf_counter()-start

    result = {
        "logical_dimension": d,
        "distinct_geometric_classes": 6,
        "full_matrix_entries": d*d,
        "compressed_matrix_entries": 36,
        "entry_reduction_factor": d*d/36,
        "certified_fidelity": float(F),
        "optimality_gap_upper": float(gap),
        "sweeps": sweeps
    }

    timing = {
        "dimension": d,
        "compressed_seconds": elapsed
    }

    # Compare the compressed result against the
    # original full-dimensional implementation.
    if d <= 24:
        expanded = [
            [G[i][j] for j in labels]
            for i in labels
        ]

        lifted_phases = [p[i] for i in labels]

        F_full,gap_full = full_certificate(
            expanded,lifted_phases
        )

        # Exact agreement of the two certificates.
        assert F_full == F
        assert gap_full == gap

        start = perf_counter()
        dense = adaptive(expanded,target=TARGET)
        dense_time = perf_counter()-start

        assert dense["status"] == "CERTIFIED_TOLERANCE_MET"

        D = Q(dense["final_fidelity_exact"])
        D_gap = Q(dense["final_gap_exact"])

        # Both intervals must contain the global optimum.
        assert D <= F+gap
        assert F <= D+D_gap

        timing["dense_seconds"] = dense_time
        timing["dense_over_compressed_ratio"] = (
            dense_time/elapsed
        )

        result["full_dimension_crosscheck"] = True

    results.append(result)
    timings.append(timing)

    print(json.dumps(result,indent=2))
    print(json.dumps(timing,indent=2))

report = {
    "checkpoint": "QN018",
    "status": "PASS",
    "exact_weighted_geometric_compression": True,
    "target_optimality_gap": str(TARGET),
    "results": results
}

(ROOT/"verification.json").write_text(
    json.dumps(report,indent=2)+"\n"
)

(ROOT/"benchmark_results.json").write_text(
    json.dumps(timings,indent=2)+"\n"
)

print("\nPASS: QN018 — Exact geometric noise compression")
