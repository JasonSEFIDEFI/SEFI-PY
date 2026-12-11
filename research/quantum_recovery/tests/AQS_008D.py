import ast
import json
import hashlib
import time
from pathlib import Path
from itertools import combinations

import numpy as np
from scipy.optimize import minimize

start = time.perf_counter()
rng = np.random.default_rng(20261212)
tol = 1e-10
d = 4

def verify(path, expected):
    p = Path(path)
    assert hashlib.sha256(p.read_bytes()).hexdigest() == expected
    return p

verify(
    "results/AQS_008C_certificate.json",
    "fdbf1bc360014275e1a6b5e7e343c0674e20151c29d8e763c7c2b95e13e9bddb"
)

source = verify(
    "tests/AQS_008B.py",
    "c19ee1a2362c10def445937b1a2a03d9cfb7e68129d3c4b8237e5bd86fdb9e64"
)

# Reuse verified functions without executing
# the previous checkpoint's top-level experiment.

names = {
    "coherent_gram", "weyl_gram", "rotation_gram",
    "mixture", "validate", "cycles", "frustration",
    "fidelity", "gram_kraus", "recovery_kraus",
    "completeness", "kraus_fidelity", "bell_fidelity",
    "phase_optimize", "rank_two_optimize"
}

tree = ast.parse(source.read_text())
nodes = [
    n for n in tree.body
    if isinstance(n, ast.FunctionDef) and n.name in names
]

assert {n.name for n in nodes} == names

exec(compile(
    ast.Module(body=nodes, type_ignores=[]),
    str(source), "exec"
))

print("AQS-008C provenance: PASS")
print("Verified functions reused:", len(nodes))

P = np.eye(d)[::-1]
records = []
best = None
max_gap = 0.
max_bell_error = 0.
broken = 0

print("\n===== ASYMMETRIC GEOMETRY SEARCH =====")

for trial in range(512):

    # Original positive-force prescription.
    # Only design labels and noise parameters vary.

    labels = rng.uniform(0, 2, (d, 2))
    labels[0] = 0

    J0 = 0.1
    alpha, beta = rng.uniform(0.25, 2, 2)

    a = (
        -np.sqrt(2)*J0
        - labels**2*np.array([alpha, beta])
    )

    family = ["momentum", "rotation"][trial % 2]
    weights = rng.dirichlet(np.ones(4))

    if family == "momentum":
        noise = rng.normal(0, 2, (4, 2))
        G = mixture(
            [weyl_gram(a, 1j*p) for p in noise],
            weights
        )
    else:
        noise = rng.uniform(-np.pi, np.pi, 4)
        G = mixture(
            [rotation_gram(a, t) for t in noise],
            weights
        )

    validate(G)

    symmetry = float(np.max(abs(G-P@G.conj()@P)))
    broken += int(symmetry > 1e-6)

    phase, v = phase_optimize(G, runs=6)
    rank2, V = rank_two_optimize(G, v, runs=4)

    K = gram_kraus(G)
    A = recovery_kraus(V)

    assert completeness(K) < tol
    assert completeness(A) < tol

    bell_error = abs(bell_fidelity(A,K)-rank2)
    assert bell_error < tol

    assert abs(kraus_fidelity(A,K)-rank2) < tol

    max_bell_error = max(max_bell_error,bell_error)

    gap = rank2-phase

    record = {
        "trial":trial,
        "family":family,
        "labels":labels.tolist(),
        "geometry":[J0,float(alpha),float(beta)],
        "noise":noise.tolist(),
        "weights":weights.tolist(),
        "symmetry_error":symmetry,
        "cycle_phase":frustration(G),
        "phase_fidelity":phase,
        "rank_two_fidelity":rank2,
        "observed_gap":gap
    }

    records.append(record)

    if gap > max_gap:
        max_gap = gap
        best = {
            **record,
            "gram_real":G.real.tolist(),
            "gram_imag":G.imag.tolist(),
            "recovery_real":V.real.tolist(),
            "recovery_imag":V.imag.tolist()
        }

    if gap > 1e-7:
        print("CANDIDATE:",trial,family,"gap:",gap)

    if (trial+1) % 64 == 0:
        print("Completed:",trial+1,"/512",
              "largest gap:",max_gap)

result = {
    "checkpoint":"AQS-008D",
    "channels":len(records),
    "symmetry_broken":broken,
    "positive_gap_candidates":sum(
        r["observed_gap"] > 1e-7 for r in records
    ),
    "largest_observed_gap":max_gap,
    "max_bell_error":max_bell_error,
    "best_candidate":best,
    "global_advantage_certified":False,
    "novelty_established":False,
    "records":records,
    "runtime_seconds":time.perf_counter()-start
}

Path("results/AQS_008D_certificate.json").write_text(
    json.dumps(result,indent=2)
)

print("\n===== SUMMARY =====")
for k,v in result.items():
    if k != "records":
        print(k,":",v)

print("AQS-008D: PASS")
print("GLOBAL ADVANTAGE: CERTIFICATION PENDING")
