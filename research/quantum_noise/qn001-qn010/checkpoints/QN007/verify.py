from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import json

def centered_gram(D):
    n = len(D)
    rows = [sum(row) / n for row in D]
    total = sum(rows) / n

    return [
        [
            -Q(1, 2) * (D[i][j] - rows[i] - rows[j] + total)
            for j in range(n)
        ]
        for i in range(n)
    ]

def quadratic(B, v):
    return sum(
        v[i] * B[i][j] * v[j]
        for i in range(len(v))
        for j in range(len(v))
    )

def coherence(D):
    return [
        [Q(1, 2**int(x)) for x in row]
        for row in D
    ]

# PART A: Exact Gaussian-compatible geometry.
points = [(0, 0), (1, 0), (0, 2), (1, 2)]

D_good = [
    [
        Q(sum((a-b)**2 for a, b in zip(x, y)))
        for y in points
    ]
    for x in points
]

B_good = centered_gram(D_good)

mean = [
    Q(sum(x[k] for x in points), len(points))
    for k in range(2)
]

X = [
    [Q(x[k])-mean[k] for k in range(2)]
    for x in points
]

# Exact PSD certificate B = X X^T.
assert B_good == [
    [sum(a*b for a, b in zip(x, y)) for y in X]
    for x in X
]

G_good = coherence(D_good)

# PART B: Physically admissible but geometrically
# incompatible with a single Gaussian phase law.
D_bad = [
    [Q(0), Q(2), Q(2)],
    [Q(2), Q(0), Q(10)],
    [Q(2), Q(10), Q(0)]
]

G_bad = coherence(D_bad)
B_bad = centered_gram(D_bad)

# Construct a valid random-unitary phase channel
# using signs (1,s,t).
a = G_bad[0][1]
b = G_bad[0][2]
c = G_bad[1][2]

law = {
    (s, t): (1 + a*s + b*t + c*s*t) / 4
    for s, t in product((-1, 1), repeat=2)
}

assert all(p > 0 for p in law.values())
assert sum(law.values()) == 1

reconstruction = [
    [
        sum(p * (1,s,t)[i] * (1,s,t)[j]
            for (s,t), p in law.items())
        for j in range(3)
    ]
    for i in range(3)
]

assert reconstruction == G_bad

# Exact negative quadratic-form witness.
v = [-2, 1, 1]

assert sum(v) == 0

witness = quadratic(B_bad, v)

assert witness == -2
assert witness < 0

# All coherence phases are compatible.
assert G_bad[0][1] * G_bad[1][2] * G_bad[2][0] > 0

result = {
    "checkpoint": "QN007",
    "status": "PASS",
    "gaussian_compatible_example": True,
    "exact_gram_factorization": True,
    "non_gaussian_example_CPTP": True,
    "non_gaussian_cycle_phase": "0",
    "gaussian_realizability_obstruction": True,
    "negative_quadratic_form": str(witness),
    "obstruction_witness": v,
    "disturbance_probabilities": {
        str(k): str(p) for k, p in law.items()
    }
}

Path("verification.json").write_text(
    json.dumps(result, indent=2) + "\n"
)

print(json.dumps(result, indent=2))
print("\nPASS: QN007 — Gaussian geometric obstruction")
