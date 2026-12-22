from fractions import Fraction as Q
from math import isqrt
from random import Random
from pathlib import Path
import json

ZERO = (Q(0),Q(0))
ONE = (Q(1),Q(0))

def add(a,b):
    return (a[0]+b[0],a[1]+b[1])

def mul(a,b):
    return (
        a[0]*b[0]-a[1]*b[1],
        a[0]*b[1]+a[1]*b[0]
    )

def conj(a):
    return (a[0],-a[1])

def scale(a,s):
    return (a[0]*s,a[1]*s)

def norm2(a):
    return a[0]**2+a[1]**2

def csum(values):
    result = ZERO

    for z in values:
        result = add(result,z)

    return result

def rational_phase(z):
    if z == ZERO:
        return ONE

    sign = 1 if z[0] >= 0 else -1
    m = max(abs(z[0]),abs(z[1]))

    x,y = sign*z[0]/m,sign*z[1]/m

    # Exact integer square-root approximation.
    # No floating-point arithmetic in the phase update.
    q = x*x+y*y
    S = 2**100

    radius = Q(
        isqrt(q.numerator*S*S//q.denominator),
        S
    )

    t = (y/(radius+x)).limit_denominator(2**24)

    p = (
        sign*(1-t*t)/(1+t*t),
        sign*2*t/(1+t*t)
    )

    assert norm2(p) == 1

    return p

def certificate(G,p):
    n = len(G)

    H = [
        [
            mul(mul(conj(p[i]),G[i][j]),p[j])
            for j in range(n)
        ]
        for i in range(n)
    ]

    A = [[z[0] for z in row] for row in H]
    B = [[z[1] for z in row] for row in H]

    F = sum(map(sum,A))/Q(n*n)

    a = min(
        A[i][j]
        for i in range(n)
        for j in range(n)
        if i != j
    )

    beta = max(sum(map(abs,row)) for row in B)

    g = n*a-beta

    if g <= 0:
        return F,None

    residual = sum(sum(row)**2 for row in B)

    return F,residual/(n*n*g)

def adaptive_recovery(G,target=Q(1,10**12)):
    n = len(G)
    p = [ONE]*n

    F,initial_gap = certificate(G,p)
    initial_F = F
    history = []
    accepted = 0

    if initial_gap is None:
        return {
            "status": "FALLBACK_REQUIRED",
            "reason": "initial certificate unavailable"
        }

    sweeps = 0

    for sweep in range(1,33):
        for i in range(n):
            h = csum(
                mul(G[i][j],p[j])
                for j in range(n)
                if i != j
            )

            candidate = rational_phase(h)

            old_score = mul(conj(p[i]),h)[0]
            new_score = mul(conj(candidate),h)[0]

            # Accept only exact improvements.
            if new_score > old_score:
                p[i] = candidate
                accepted += 1

        F_new,gap = certificate(G,p)

        assert F_new >= F

        F = F_new
        sweeps = sweep

        history.append({
            "sweep": sweep,
            "fidelity": float(F),
            "certified_gap_upper":
                None if gap is None else float(gap)
        })

        if gap is not None and gap <= target:
            break

    F,gap = certificate(G,p)

    success = gap is not None and gap <= target

    return {
        "status": "CERTIFIED_TOLERANCE_MET" if success
                  else "FALLBACK_REQUIRED",
        "dimension": n,
        "initial_fidelity": float(initial_F),
        "initial_gap_upper": float(initial_gap),
        "final_fidelity_exact": str(F),
        "final_fidelity_numeric": float(F),
        "final_gap_exact": None if gap is None else str(gap),
        "final_gap_numeric": None if gap is None else float(gap),
        "sweeps": sweeps,
        "accepted_coordinate_updates": accepted,
        "history": history
    }

# --------------------------------------------------
# TEST 1: QN014/QN015 NEAR-COMPATIBLE CHANNEL
# --------------------------------------------------

n = 4
r = Q(4,5)

G = [
    [ONE if i==j else (r,Q(0)) for j in range(n)]
    for i in range(n)
]

eta = (Q(399,401),Q(40,401))

G[2][3] = scale(eta,r)
G[3][2] = conj(G[2][3])

delta = (
    G[2][3][0]-r,
    G[2][3][1]
)

# Exact PSD certificate from the QN014 construction.
assert norm2(delta) < (1-r)**2

results = {
    "QN014_near_compatible": adaptive_recovery(G)
}

assert results["QN014_near_compatible"][
    "status"
] == "CERTIFIED_TOLERANCE_MET"

# --------------------------------------------------
# TEST 2: CONSTRUCTED RANDOM-UNITARY CHANNEL FAMILY
# --------------------------------------------------

rng = Random(1601)

pool = [
    ONE,
    (Q(-1),Q(0)),
    (Q(0),Q(1)),
    (Q(0),Q(-1)),
    (Q(3,5),Q(4,5)),
    (Q(3,5),Q(-4,5))
]

assert all(norm2(p)==1 for p in pool)

for n in (4,8,16):
    law = [
        (Q(4,5),[ONE]*n),
        (Q(1,10),[rng.choice(pool) for _ in range(n)]),
        (Q(1,10),[rng.choice(pool) for _ in range(n)])
    ]

    assert sum(w for w,v in law) == 1

    # Positive weighted outer products certify PSD.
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

    result = adaptive_recovery(G)

    assert result["status"] == "CERTIFIED_TOLERANCE_MET"

    results[f"random_unitary_d{n}"] = result

# --------------------------------------------------
# TEST 3: INCONCLUSIVE CONTROL
# --------------------------------------------------

strong = [
    [ONE if i==j else (Q(-1,2),Q(0))
     for j in range(3)]
    for i in range(3)
]

control = adaptive_recovery(strong)

assert control["status"] == "FALLBACK_REQUIRED"

report = {
    "checkpoint": "QN016",
    "status": "PASS",
    "target_optimality_gap": "1/1000000000000",
    "exact_rational_phase_updates": True,
    "results": results,
    "strong_frustration_control": control
}

Path("verification.json").write_text(
    json.dumps(report,indent=2) + "\n"
)

print(json.dumps(report,indent=2))
print("\nPASS: QN016 — Adaptive geometric recovery")
