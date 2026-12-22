from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import json

def psd(A):
    A = [[Q(x) for x in row] for row in A]

    while A:
        pivot = A[0][0]

        if pivot < 0:
            return False

        if pivot == 0:
            if any(A[0]):
                return False

            A = [row[1:] for row in A[1:]]
        else:
            A = [
                [
                    A[i][j] - A[i][0]*A[0][j]/pivot
                    for j in range(1, len(A))
                ]
                for i in range(1, len(A))
            ]

    return True

def centered_gram(D):
    n = len(D)
    means = [sum(row)/n for row in D]
    total = sum(means)/n

    return [
        [
            -(D[i][j]-means[i]-means[j]+total)/2
            for j in range(n)
        ]
        for i in range(n)
    ]

def dyadic_distance(x):
    x = abs(Q(x))

    if x.numerator != 1:
        return None

    d = x.denominator

    if d & (d-1):
        return None

    return Q(d.bit_length()-1)

def classify(G, labels=None):
    G = [[Q(x) for x in row] for row in G]
    n = len(G)

    result = {}

    admissible = (
        all(len(row) == n for row in G)
        and all(G[i][i] == 1 for i in range(n))
        and all(G[i][j] == G[j][i]
                for i in range(n) for j in range(n))
        and psd(G)
    )

    result["CPTP"] = admissible

    if not admissible:
        result["classification"] = "INVALID_CHANNEL"
        return result

    if any(G[i][j] == 0
           for i in range(n) for j in range(n)):
        result["classification"] = "FINITE_GAUSSIAN_REJECTED"
        result["reason"] = "zero coherence"
        return result

    # Complete support: triangle products determine
    # sign-gauge compatibility for real matrices.
    for i in range(1, n):
        for j in range(i+1, n):
            if G[0][i]*G[i][j]*G[j][0] < 0:
                result["classification"] = "GAUSSIAN_REJECTED"
                result["reason"] = "cycle phase obstruction"
                return result

    D = [
        [dyadic_distance(x) for x in row]
        for row in G
    ]

    if any(x is None for row in D for x in row):
        result["classification"] = "INCONCLUSIVE_NON_DYADIC"
        return result

    B = centered_gram(D)

    if not psd(B):
        result["classification"] = "GAUSSIAN_REJECTED"
        result["reason"] = "non-Euclidean coherence distances"
        return result

    result["classification"] = "GAUSSIAN_COMPATIBLE"
    result["free_geometry_compatible"] = True

    if labels is not None:
        assert labels == [(0,0),(1,0),(0,1),(2,2)]

        a = D[0][1]
        b = D[0][2]
        c = (a+b-D[1][2])/2

        M = [[a,c],[c,b]]

        reconstructed = [
            [
                sum(
                    (x[i]-y[i])*M[i][j]*(x[j]-y[j])
                    for i in range(2) for j in range(2)
                )
                for y in labels
            ]
            for x in labels
        ]

        result["fixed_geometry_compatible"] = (
            psd(M) and reconstructed == D
        )

        result["normalized_covariance"] = [
            [str(x) for x in row] for row in M
        ]

    return result

labels = [(0,0),(1,0),(0,1),(2,2)]

cases = {
    "QN001_A": [
        [1,Q(1,2),Q(1,2)],
        [Q(1,2),1,Q(1,2)],
        [Q(1,2),Q(1,2),1]
    ],

    "QN001_B": [
        [1,Q(-1,2),Q(-1,2)],
        [Q(-1,2),1,Q(-1,2)],
        [Q(-1,2),Q(-1,2),1]
    ],

    "QN007_non_gaussian": [
        [1,Q(1,4),Q(1,4)],
        [Q(1,4),1,Q(1,1024)],
        [Q(1,4),Q(1,1024),1]
    ],

    "zero_coherence": [
        [1,0],
        [0,1]
    ],

    "invalid_channel": [
        [1,2],
        [2,1]
    ],

    "non_dyadic": [
        [1,Q(1,3)],
        [Q(1,3),1]
    ]
}

results = {
    name: classify(G)
    for name,G in cases.items()
}

assert results["QN001_A"]["classification"] == "GAUSSIAN_COMPATIBLE"
assert results["QN001_B"]["reason"] == "cycle phase obstruction"
assert results["QN007_non_gaussian"]["reason"] == "non-Euclidean coherence distances"
assert results["invalid_channel"]["classification"] == "INVALID_CHANNEL"
assert results["non_dyadic"]["classification"] == "INCONCLUSIVE_NON_DYADIC"
assert results["zero_coherence"]["reason"] == "zero coherence"

# Construct the QN009 fixed-geometry Gaussian case.
M = [[Q(1),Q(-1,2)],[Q(-1,2),Q(2)]]

G_good = [
    [
        Q(1,2**int(sum(
            (x[i]-y[i])*M[i][j]*(x[j]-y[j])
            for i in range(2) for j in range(2)
        )))
        for y in labels
    ]
    for x in labels
]

G_bad = [
    [1,Q(1,2),Q(1,4),1],
    [Q(1,2),1,Q(1,8),Q(1,2)],
    [Q(1,4),Q(1,8),1,Q(1,4)],
    [1,Q(1,2),Q(1,4),1]
]

results["QN009_Gaussian"] = classify(G_good, labels)
results["QN009_alternative"] = classify(G_bad, labels)

assert results["QN009_Gaussian"]["fixed_geometry_compatible"]
assert results["QN009_alternative"]["free_geometry_compatible"]
assert not results["QN009_alternative"]["fixed_geometry_compatible"]

report = {
    "checkpoint": "QN010",
    "status": "PASS",
    "exact_arithmetic": True,
    "cases_verified": len(results),
    "results": results
}

Path("verification.json").write_text(
    json.dumps(report, indent=2) + "\n"
)

print(json.dumps(report, indent=2))
print("\nPASS: QN010 — Integrated noise characterization")
