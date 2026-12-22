from fractions import Fraction as Q
from pathlib import Path
from random import Random
from statistics import median
from time import perf_counter
from tempfile import TemporaryDirectory
from contextlib import redirect_stdout
import io
import json
import os
import platform
import runpy

import numpy as np
import cvxpy as cp

ROOT = Path(__file__).resolve().parent

# Load QN016 without overwriting its recorded results.
cwd = os.getcwd()

with TemporaryDirectory() as tmp:
    try:
        os.chdir(tmp)

        with redirect_stdout(io.StringIO()):
            qn016 = runpy.run_path(
                str(ROOT.parent/"QN016"/"verify.py")
            )
    finally:
        os.chdir(cwd)

adaptive = qn016["adaptive_recovery"]
mul = qn016["mul"]
conj = qn016["conj"]
scale = qn016["scale"]
csum = qn016["csum"]

ONE = (Q(1),Q(0))
TARGET = Q(1,10**8)
REPEATS = 3

pool = [
    ONE,
    (Q(-1),Q(0)),
    (Q(0),Q(1)),
    (Q(0),Q(-1)),
    (Q(3,5),Q(4,5)),
    (Q(3,5),Q(-4,5))
]

def generate_channel(n,seed):
    rng = Random(seed)

    law = [
        (Q(4,5),[ONE]*n),
        (Q(1,10),[rng.choice(pool) for _ in range(n)]),
        (Q(1,10),[rng.choice(pool) for _ in range(n)])
    ]

    # PSD by positive weighted outer products.
    G = [
        [
            csum(
                scale(mul(v[i],conj(v[j])),w)
                for w,v in law
            )
            for j in range(n)
        ]
        for i in range(n)
    ]

    assert all(G[i][i] == ONE for i in range(n))

    return G

def semidefinite_recovery(G):
    n = len(G)

    start = perf_counter()

    C = cp.Variable((n,n),hermitian=True)

    problem = cp.Problem(
        cp.Maximize(cp.real(cp.trace(G @ C))/(n*n)),
        [
            C >> 0,
            cp.diag(C) == np.ones(n)
        ]
    )

    value = problem.solve(
        solver=cp.SCS,
        eps=1e-8,
        max_iters=100000,
        warm_start=False,
        verbose=False
    )

    elapsed = perf_counter()-start

    assert problem.status == cp.OPTIMAL

    matrix = (C.value+C.value.conj().T)/2

    return {
        "fidelity": float(value),
        "elapsed_seconds": elapsed,
        "solver_seconds": float(problem.solver_stats.solve_time),
        "minimum_eigenvalue":
            float(np.linalg.eigvalsh(matrix)[0]),
        "diagonal_residual":
            float(np.max(np.abs(np.diag(matrix)-1))),
        "solver_status": problem.status
    }

benchmark = []
verification = []

for n in (4,8,16,32):
    print(f"Benchmarking dimension {n}...",flush=True)

    G = generate_channel(n,1701+n)

    G_numeric = np.array([
        [complex(float(a),float(b)) for a,b in row]
        for row in G
    ])

    geometric_times = []

    for trial in range(REPEATS):
        start = perf_counter()
        fast = adaptive(G,target=TARGET)
        geometric_times.append(perf_counter()-start)

        assert fast["status"] == "CERTIFIED_TOLERANCE_MET"

    L_exact = Q(fast["final_fidelity_exact"])
    gap_exact = Q(fast["final_gap_exact"])

    assert gap_exact <= TARGET

    L = float(L_exact)
    U = float(L_exact+gap_exact)

    sdp_runs = [
        semidefinite_recovery(G_numeric)
        for _ in range(REPEATS)
    ]

    sdp_time = median(
        r["elapsed_seconds"] for r in sdp_runs
    )

    geometric_time = median(geometric_times)

    # Numerical solver agreement is a cross-check,
    # not an exact optimality certificate.
    for r in sdp_runs:
        assert L-5e-7 <= r["fidelity"] <= U+5e-7
        assert r["minimum_eigenvalue"] >= -1e-6
        assert r["diagonal_residual"] <= 1e-6

    record = {
        "dimension": n,
        "geometric_fidelity": L,
        "certified_gap_upper": float(gap_exact),
        "sdp_fidelity": median(
            r["fidelity"] for r in sdp_runs
        ),
        "geometric_median_seconds": geometric_time,
        "sdp_median_seconds": sdp_time,
        "sdp_solver_only_median_seconds": median(
            r["solver_seconds"] for r in sdp_runs
        ),
        "measured_speed_ratio_sdp_over_geometric":
            sdp_time/geometric_time,
        "geometric_sweeps": fast["sweeps"]
    }

    benchmark.append(record)

    verification.append({
        "dimension": n,
        "certified_tolerance_met": True,
        "sdp_agreement_verified": True,
        "sdp_numerical_feasibility_verified": True
    })

    print(json.dumps(record,indent=2),flush=True)

report = {
    "checkpoint": "QN017",
    "status": "PASS",
    "target_geometric_gap": str(TARGET),
    "comparison_solver": "SCS",
    "cases": verification
}

details = {
    "platform": platform.platform(),
    "python_version": platform.python_version(),
    "numpy_version": np.__version__,
    "cvxpy_version": cp.__version__,
    "repeats": REPEATS,
    "results": benchmark
}

(ROOT/"verification.json").write_text(
    json.dumps(report,indent=2)+"\n"
)

(ROOT/"benchmark_results.json").write_text(
    json.dumps(details,indent=2)+"\n"
)

print(json.dumps(report,indent=2))
print("\nPASS: QN017 — Comparative recovery benchmark")
