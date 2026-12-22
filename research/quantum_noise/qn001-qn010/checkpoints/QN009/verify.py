from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import json

labels = [(0,0), (1,0), (0,1), (2,2)]

def distances(points, M):
    result = []

    for x in points:
        row = []

        for y in points:
            v = [a-b for a,b in zip(x,y)]

            row.append(sum(
                v[i]*M[i][j]*v[j]
                for i in range(2)
                for j in range(2)
            ))

        result.append(row)

    return result

def reconstruct(D):
    a = D[0][1]
    b = D[0][2]
    c = (a+b-D[1][2])/2

    return [[a,c],[c,b]]

def psd(M):
    return (
        M[0][0] >= 0
        and M[1][1] >= 0
        and M[0][0]*M[1][1]-M[0][1]**2 >= 0
    )

def log_free_checks(G):
    a = G[0][1]
    b = G[0][2]
    c = G[1][2]

    return [
        G[0][3]*c**4 == a**8*b**8,
        G[1][3]*c**2 == a**3*b**6,
        G[2][3]*c**2 == a**6*b**3
    ]

# PART A: Gaussian covariance reconstruction.
M = [
    [Q(1), Q(-1,2)],
    [Q(-1,2), Q(2)]
]

assert psd(M)

D_good = distances(labels, M)
M_reconstructed = reconstruct(D_good)

assert M_reconstructed == M
assert distances(labels, M_reconstructed) == D_good

G_good = [
    [Q(1,2**int(x)) for x in row]
    for row in D_good
]

assert all(log_free_checks(G_good))

# PART B: Non-Gaussian sign disturbances acting
# on exactly the same physical encoding labels.
law = {
    (s,t): (1+Q(1,2)*s)*(1+Q(1,4)*t)/4
    for s,t in product((-1,1), repeat=2)
}

assert all(p > 0 for p in law.values())
assert sum(law.values()) == 1

G_bad = [
    [
        sum(
            p*s**(abs(x[0]-y[0]))
             *t**(abs(x[1]-y[1]))
            for (s,t),p in law.items()
        )
        for y in labels
    ]
    for x in labels
]

assert G_bad[0][1] == Q(1,2)
assert G_bad[0][2] == Q(1,4)
assert G_bad[1][2] == Q(1,8)
assert G_bad[0][3] == 1

bad_checks = log_free_checks(G_bad)

assert not any(bad_checks)

# PART C: The same non-Gaussian channel admits
# a Gaussian representation if we change geometry.
alternative_labels = [(0,0), (1,0), (0,1), (0,0)]

alternative_M = [
    [Q(1), Q(0)],
    [Q(0), Q(2)]
]

D_alt = distances(alternative_labels, alternative_M)

G_alt = [
    [Q(1,2**int(x)) for x in row]
    for row in D_alt
]

assert psd(alternative_M)
assert G_alt == G_bad

result = {
    "checkpoint": "QN009",
    "status": "PASS",
    "CP012_geometry": labels,
    "exact_covariance_reconstruction": True,
    "reconstructed_covariance": [
        [str(x) for x in row]
        for row in M_reconstructed
    ],
    "gaussian_consistency_checks": log_free_checks(G_good),
    "non_gaussian_consistency_checks": bad_checks,
    "non_gaussian_fixed_geometry_rejected": True,
    "alternative_geometry_gaussian_compatible": True
}

Path("verification.json").write_text(
    json.dumps(result, indent=2) + "\n"
)

print(json.dumps(result, indent=2))
print("\nPASS: QN009 — Fixed-geometry noise spectroscopy")
