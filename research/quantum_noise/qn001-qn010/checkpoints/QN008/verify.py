from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import json

def obstruction(lower, upper, v):
    assert sum(v) == 0

    positive_upper = Q(1)
    negative_lower = Q(1)

    for i in range(len(v)):
        for j in range(i+1, len(v)):
            exponent = v[i]*v[j]

            if exponent > 0:
                positive_upper *= upper[i][j]**exponent

            elif exponent < 0:
                negative_lower *= lower[i][j]**(-exponent)

    return negative_lower-positive_upper

def bounds(G, eps):
    n = len(G)

    lower = [
        [
            Q(1) if i == j else max(Q(0), G[i][j]-eps)
            for j in range(n)
        ]
        for i in range(n)
    ]

    upper = [
        [
            Q(1) if i == j else min(Q(1), G[i][j]+eps)
            for j in range(n)
        ]
        for i in range(n)
    ]

    return lower, upper

G_bad = [
    [Q(1), Q(1,4), Q(1,4)],
    [Q(1,4), Q(1), Q(1,1024)],
    [Q(1,4), Q(1,1024), Q(1)]
]

v = [-2, 1, 1]

def margin(eps):
    lower, upper = bounds(G_bad, eps)
    return obstruction(lower, upper, v)

assert margin(Q(0)) == Q(3, 1024)

# Certify robustness under simultaneous independent
# uncertainty in every off-diagonal magnitude.
eps = Q(1, 400)

assert margin(eps) > 0

# Exact rational bisection for the limiting radius
# of this particular obstruction certificate.
lo = Q(0)
hi = Q(1, 100)

assert margin(lo) > 0
assert margin(hi) <= 0

for _ in range(48):
    mid = (lo+hi)/2

    if margin(mid) > 0:
        lo = mid
    else:
        hi = mid

assert margin(lo) > 0
assert margin(hi) <= 0

# Negative control: a Gaussian-compatible geometry.
points = [(0,0), (1,0), (0,2), (1,2)]

G_good = [
    [
        Q(1, 2**sum((a-b)**2 for a,b in zip(x,y)))
        for y in points
    ]
    for x in points
]

lower, upper = bounds(G_good, Q(0))

tested = 0

for w in product(range(-3,4), repeat=4):
    if sum(w) == 0 and any(w):
        assert obstruction(lower, upper, w) <= 0
        tested += 1

result = {
    "checkpoint": "QN008",
    "status": "PASS",
    "exact_log_free_certificate": True,
    "simultaneous_error_radius": str(eps),
    "simultaneous_error_radius_numeric": float(eps),
    "guaranteed_margin": str(margin(eps)),
    "guaranteed_margin_numeric": float(margin(eps)),
    "limiting_radius_lower_exact": str(lo),
    "limiting_radius_upper_exact": str(hi),
    "limiting_radius_lower_numeric": float(lo),
    "limiting_radius_upper_numeric": float(hi),
    "gaussian_control_witnesses_tested": tested
}

Path("verification.json").write_text(
    json.dumps(result, indent=2) + "\n"
)

print(json.dumps(result, indent=2))
print("\nPASS: QN008 — Robust Gaussian obstruction")
