from fractions import Fraction as Q
from pathlib import Path
import json

# Exact sixth roots of unity in the basis (1, z),
# where z = exp(i*pi/3) and z^2 = z - 1.

roots = [
    (1, 0),
    (0, 1),
    (-1, 1),
    (-1, 0),
    (0, -1),
    (1, -1)
]

N = 6

def moment(p, k):
    return tuple(
        sum(p[j] * roots[(j*k) % N][c]
            for j in range(N))
        for c in range(2)
    )

def channel(p, labels):
    return [
        [moment(p, x-y) for y in labels]
        for x in labels
    ]

def rank(rows):
    A = [[Q(x) for x in row] for row in rows]
    r = 0

    for c in range(len(A[0])):
        pivot = next(
            (i for i in range(r, len(A)) if A[i][c]),
            None
        )

        if pivot is None:
            continue

        A[r], A[pivot] = A[pivot], A[r]

        v = A[r][c]
        A[r] = [x/v for x in A[r]]

        for i in range(len(A)):
            if i != r:
                v = A[i][c]
                A[i] = [
                    x-v*y for x, y in zip(A[i], A[r])
                ]

        r += 1

    return r

def measurement_matrix(labels):
    diffs = sorted({x-y for x in labels for y in labels})

    return [
        [roots[(j*k) % N][c] for j in range(N)]
        for k in diffs
        for c in range(2)
    ]

# Positive baseline distribution.
base = [Q(1, 12)] * N
base[0] += Q(1, 2)

# Disturbance direction invisible to frequencies 0, 1, 2.
v = [Q((-1)**j, 24) for j in range(N)]

A = [x+y for x, y in zip(base, v)]
B = [x-y for x, y in zip(base, v)]

assert A != B

for p in (A, B):
    assert sum(p) == 1
    assert all(x > 0 for x in p)

# Both distributions are indistinguishable
# under the original three-level geometry.
original = [0, 1, 2]

assert channel(A, original) == channel(B, original)

for k in (1, 2):
    assert moment(A, k) == (Q(1, 2), Q(0))
    assert moment(B, k) == (Q(1, 2), Q(0))

# But an additional encoding separation exposes
# the previously invisible Fourier component.
extended = [0, 1, 2, 3]

assert channel(A, extended) != channel(B, extended)

assert moment(A, 3) == (Q(3, 4), Q(0))
assert moment(B, 3) == (Q(1, 4), Q(0))

r1 = rank(measurement_matrix(original))
r2 = rank(measurement_matrix(extended))

assert r1 == 5
assert r2 == 6

result = {
    "checkpoint": "QN003",
    "status": "PASS",
    "distribution_A": [str(p) for p in A],
    "distribution_B": [str(p) for p in B],
    "distinct_positive_distributions": True,
    "original_channels_identical": True,
    "extended_channels_distinct": True,
    "original_measurement_rank": r1,
    "extended_measurement_rank": r2,
    "original_nullity": N-r1,
    "extended_nullity": N-r2,
    "third_harmonic_A": "3/4",
    "third_harmonic_B": "1/4"
}

Path("verification.json").write_text(
    json.dumps(result, indent=2) + "\n"
)

print(json.dumps(result, indent=2))
print("\nPASS: QN003 — Geometry-dependent identifiability")
