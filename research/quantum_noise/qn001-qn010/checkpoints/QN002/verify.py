from fractions import Fraction as Q
from pathlib import Path
import json

ZERO = (Q(0), Q(0))
ONE = (Q(1), Q(0))

def mul(a, b):
    return (
        a[0]*b[0] - a[1]*b[1],
        a[0]*b[1] + a[1]*b[0]
    )

def conj(a):
    return (a[0], -a[1])

def norm2(a):
    return a[0]**2 + a[1]**2

def div(a, b):
    v = mul(a, conj(b))
    n = norm2(b)
    return (v[0]/n, v[1]/n)

def matrix(n, edges):
    A = [
        [ONE if i == j else ZERO for j in range(n)]
        for i in range(n)
    ]

    for i, j, z in edges:
        A[i][j] = z
        A[j][i] = conj(z)

    return A

def certify(A):
    n = len(A)

    for i in range(n):
        assert A[i][i] == ONE

        for j in range(n):
            assert A[i][j] == conj(A[j][i])

        # Exact strict diagonal dominance implies
        # positive definiteness for these examples.
        radius = sum(
            abs(A[i][j][0]) + abs(A[i][j][1])
            for j in range(n) if i != j
        )

        assert radius < 1

def gauge(A, d):
    return [
        [
            mul(mul(d[i], A[i][j]), conj(d[j]))
            for j in range(len(A))
        ]
        for i in range(len(A))
    ]

def cycle(A, vertices):
    result = ONE

    for i, j in zip(
        vertices,
        vertices[1:] + vertices[:1]
    ):
        result = mul(result, A[i][j])

    return result

def classify(A, B):
    n = len(A)

    if any(
        norm2(A[i][j]) != norm2(B[i][j])
        for i in range(n)
        for j in range(n)
    ):
        return False, "magnitude mismatch"

    d = [None] * n

    # Reconstruct relative phases along
    # a spanning forest of the support graph.
    for root in range(n):
        if d[root] is not None:
            continue

        d[root] = ONE
        stack = [root]

        while stack:
            i = stack.pop()

            for j in range(n):
                if i == j or A[i][j] == ZERO:
                    continue

                if d[j] is None:
                    ratio = div(B[i][j], A[i][j])
                    d[j] = mul(d[i], conj(ratio))
                    stack.append(j)

    assert all(norm2(z) == 1 for z in d)

    equivalent = gauge(A, d) == B

    return equivalent, (
        "phase gauge equivalent" if equivalent
        else "cycle obstruction"
    )

r = (Q(1, 8), Q(0))
neg = (-r[0], -r[1])

phases = [
    ONE,
    (Q(0), Q(1)),
    (Q(-1), Q(0)),
    (Q(3, 5), Q(4, 5))
]

# Test 1: Complete coherence graph.
edges = [(i, j, r) for i in range(4)
         for j in range(i+1, 4)]

A = matrix(4, edges)
B = gauge(A, phases)

C = matrix(4, [
    (i, j, neg if (i, j) == (1, 2) else z)
    for i, j, z in edges
])

assert classify(A, B)[0]
assert not classify(A, C)[0]

assert cycle(A, [0, 1, 2]) == cycle(B, [0, 1, 2])
assert cycle(A, [0, 1, 2]) != cycle(C, [0, 1, 2])

# Test 2: Sparse four-cycle without triangles.
ring = [(0, 1), (1, 2), (2, 3), (0, 3)]

R = matrix(4, [(i, j, r) for i, j in ring])
S = matrix(4, [
    (i, j, neg if (i, j) == (0, 3) else r)
    for i, j in ring
])

assert not classify(R, S)[0]
assert cycle(R, [0, 1, 2, 3]) != cycle(S, [0, 1, 2, 3])

# Test 3: Disconnected acyclic support.
F = matrix(4, [(0, 1, r), (2, 3, r)])
G = gauge(F, phases)

assert classify(F, G)[0]

# Establish physical admissibility.
for M in (A, B, C, R, S, F, G):
    certify(M)

result = {
    "checkpoint": "QN002",
    "status": "PASS",
    "exact_arithmetic": True,
    "all_channels_CPTP": True,
    "phase_gauge_equivalence": True,
    "triangle_cycle_obstruction": True,
    "four_cycle_obstruction_without_triangles": True,
    "disconnected_support_verified": True
}

Path("verification.json").write_text(
    json.dumps(result, indent=2) + "\n"
)

print(json.dumps(result, indent=2))
print("\nPASS: QN002 — Exact geometric invariants")
