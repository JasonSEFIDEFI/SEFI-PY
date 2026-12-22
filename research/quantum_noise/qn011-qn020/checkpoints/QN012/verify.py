from fractions import Fraction as Q
from pathlib import Path
import json

ZERO = (Q(0), Q(0))
ONE = (Q(1), Q(0))

def add(a,b):
    return (a[0]+b[0], a[1]+b[1])

def sub(a,b):
    return (a[0]-b[0], a[1]-b[1])

def mul(a,b):
    return (
        a[0]*b[0]-a[1]*b[1],
        a[0]*b[1]+a[1]*b[0]
    )

def conj(a):
    return (a[0], -a[1])

def scale(a,s):
    return (a[0]*s,a[1]*s)

def norm2(a):
    return a[0]**2+a[1]**2

def real_matrix(G):
    return [[(Q(x),Q(0)) for x in row] for row in G]

def gram_factorization(G):
    n = len(G)
    R = [row[:] for row in G]
    columns = []

    assert all(G[i][i] == ONE for i in range(n))
    assert all(
        G[i][j] == conj(G[j][i])
        for i in range(n)
        for j in range(n)
    )

    # Exact Hermitian LDL factorization,
    # without irrational square-root arithmetic.
    for k in range(n):
        p = R[k][k][0]

        assert R[k][k][1] == 0
        assert p >= 0

        if p == 0:
            assert all(z == ZERO for z in R[k])
            continue

        u = [scale(R[i][k],1/p) for i in range(n)]

        assert u[k] == ONE
        assert all(u[i] == ZERO for i in range(k))

        columns.append((p,u))

        R = [
            [
                sub(R[i][j],scale(mul(u[i],conj(u[j])),p))
                for j in range(n)
            ]
            for i in range(n)
        ]

    assert all(z == ZERO for row in R for z in row)

    reconstructed = []

    for i in range(n):
        row = []

        for j in range(n):
            z = ZERO

            for p,u in columns:
                z = add(z,scale(mul(u[i],conj(u[j])),p))

            row.append(z)

        reconstructed.append(row)

    assert reconstructed == G

    return columns

def characterize(G):
    columns = gram_factorization(G)

    n = len(G)

    return {
        "minimal_environment_dimension": len(columns),
        "exact_gram_reconstruction": True,
        "squared_environment_trace_distances": [
            [str(1-norm2(G[i][j])) for j in range(n)]
            for i in range(n)
        ],
        "positive_metric_weights": [
            str(p) for p,u in columns
        ]
    }

A = real_matrix([
    [1,Q(1,2),Q(1,2)],
    [Q(1,2),1,Q(1,2)],
    [Q(1,2),Q(1,2),1]
])

B = real_matrix([
    [1,Q(-1,2),Q(-1,2)],
    [Q(-1,2),1,Q(-1,2)],
    [Q(-1,2),Q(-1,2),1]
])

a = characterize(A)
b = characterize(B)

assert a["minimal_environment_dimension"] == 3
assert b["minimal_environment_dimension"] == 2

assert (
    a["squared_environment_trace_distances"]
    == b["squared_environment_trace_distances"]
)

assert 1-norm2(A[0][1]) == Q(3,4)

cycle_A = mul(mul(A[0][1],A[1][2]),A[2][0])
cycle_B = mul(mul(B[0][1],B[1][2]),B[2][0])

assert cycle_A == (Q(1,8),Q(0))
assert cycle_B == (Q(-1,8),Q(0))

# Complex phase-gauge invariance.
phases = [
    ONE,
    (Q(0),Q(1)),
    (Q(3,5),Q(4,5))
]

C = [
    [
        mul(mul(phases[i],A[i][j]),conj(phases[j]))
        for j in range(3)
    ]
    for i in range(3)
]

c = characterize(C)

assert c["minimal_environment_dimension"] == 3
assert (
    c["squared_environment_trace_distances"]
    == a["squared_environment_trace_distances"]
)

cycle_C = mul(mul(C[0][1],C[1][2]),C[2][0])

assert cycle_C == cycle_A

# Extremal controls.
fully_coherent = real_matrix([
    [1,1,1],
    [1,1,1],
    [1,1,1]
])

fully_dephased = real_matrix([
    [1,0,0],
    [0,1,0],
    [0,0,1]
])

assert characterize(fully_coherent)[
    "minimal_environment_dimension"
] == 1

assert characterize(fully_dephased)[
    "minimal_environment_dimension"
] == 3

result = {
    "checkpoint": "QN012",
    "status": "PASS",
    "exact_complex_gram_factorization": True,
    "channel_A": a,
    "channel_B": b,
    "identical_pairwise_distinguishability": True,
    "distinct_minimal_environment_dimensions": True,
    "complex_phase_gauge_invariance": True,
    "fully_coherent_environment_dimension": 1,
    "fully_dephased_environment_dimension": 3
}

Path("verification.json").write_text(
    json.dumps(result,indent=2) + "\n"
)

print(json.dumps(result,indent=2))
print("\nPASS: QN012 — Minimal environmental geometry")
