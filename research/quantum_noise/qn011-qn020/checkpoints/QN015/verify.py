from fractions import Fraction as Q
from pathlib import Path
import json

ZERO = (Q(0),Q(0))
ONE = (Q(1),Q(0))

def add(a,b):
    return (a[0]+b[0],a[1]+b[1])

def sub(a,b):
    return (a[0]-b[0],a[1]-b[1])

def mul(a,b):
    return (
        a[0]*b[0]-a[1]*b[1],
        a[0]*b[1]+a[1]*b[0]
    )

def conj(a):
    return (a[0],-a[1])

def scale(a,s):
    return (a[0]*s,a[1]*s)

def psd(M):
    R = [row[:] for row in M]

    if not all(
        R[i][j] == conj(R[j][i])
        for i in range(len(R))
        for j in range(len(R))
    ):
        return False

    while R:
        p = R[0][0][0]

        if R[0][0][1] != 0 or p < 0:
            return False

        if p == 0:
            if any(x != ZERO for x in R[0]):
                return False

            R = [row[1:] for row in R[1:]]
        else:
            R = [
                [
                    sub(
                        R[i][j],
                        scale(mul(R[i][0],R[0][j]),1/p)
                    )
                    for j in range(1,len(R))
                ]
                for i in range(1,len(R))
            ]

    return True

def uniform_channel(n,r):
    return [
        [ONE if i == j else (r,Q(0))
         for j in range(n)]
        for i in range(n)
    ]

def certificate(H):
    n = len(H)

    assert n >= 2
    assert psd(H)
    assert all(H[i][i] == ONE for i in range(n))

    A = [[z[0] for z in row] for row in H]
    B = [[z[1] for z in row] for row in H]

    a = min(
        A[i][j]
        for i in range(n)
        for j in range(n)
        if i != j
    )

    beta = max(
        sum(abs(x) for x in row)
        for row in B
    )

    g = n*a-beta

    F = sum(sum(row) for row in A)/Q(n*n)

    if g <= 0:
        return {
            "status": "INCONCLUSIVE",
            "simple_fidelity": str(F),
            "geometric_gap_parameter": str(g)
        }

    imaginary_row_sums = [sum(row) for row in B]

    residual_squared = sum(
        x*x for x in imaginary_row_sums
    )

    delta = residual_squared/(n*g)

    # Explicit dual certificate:
    # diag(Re(H*1)) - H + delta*I >= 0.
    y = [sum(row)+delta for row in A]

    dual_slack = [
        [
            sub((y[i],Q(0)) if i==j else ZERO,H[i][j])
            for j in range(n)
        ]
        for i in range(n)
    ]

    # Independently verify the analytical bound
    # through exact Hermitian PSD elimination.
    assert psd(dual_slack)

    upper = sum(y)/Q(n*n)
    regret = upper-F

    assert regret == residual_squared/(n*n*g)
    assert regret >= 0

    return {
        "status": "CERTIFIED_OPTIMAL" if regret == 0
                  else "CERTIFIED_NEAR_OPTIMAL",
        "simple_fidelity": str(F),
        "simple_fidelity_numeric": float(F),
        "geometric_gap_parameter": str(g),
        "imaginary_row_sum_residual_squared":
            str(residual_squared),
        "optimum_upper_bound": str(upper),
        "optimality_gap_upper": str(regret),
        "optimality_gap_upper_numeric": float(regret),
        "exact_dual_certificate": True
    }

# --------------------------------------------------
# TEST 1: EXACTLY COMPATIBLE BASELINE
# --------------------------------------------------

n = 4
r = Q(4,5)

baseline = uniform_channel(n,r)

BASE = certificate(baseline)

assert BASE["status"] == "CERTIFIED_OPTIMAL"
assert BASE["simple_fidelity"] == "17/20"

# --------------------------------------------------
# TEST 2: BALANCED NONZERO PHASE FRUSTRATION
# --------------------------------------------------

balanced = uniform_channel(n,r)
b = Q(1,20)

for i,j in [(0,1),(1,2),(2,3),(3,0)]:
    balanced[i][j] = (r,b)
    balanced[j][i] = (r,-b)

cycle = mul(
    mul(balanced[0][1],balanced[1][2]),
    balanced[2][0]
)

# A genuinely nonzero closed-cycle phase.
assert cycle[1] != 0

BAL = certificate(balanced)

assert BAL["status"] == "CERTIFIED_OPTIMAL"
assert BAL["simple_fidelity"] == "17/20"
assert BAL["imaginary_row_sum_residual_squared"] == "0"
assert BAL["optimality_gap_upper"] == "0"

# --------------------------------------------------
# TEST 3: IMPROVE THE QN014 CERTIFICATE
# --------------------------------------------------

near = uniform_channel(n,r)

eta = (Q(399,401),Q(40,401))

near[2][3] = scale(eta,r)
near[3][2] = conj(near[2][3])

NEAR = certificate(near)

assert NEAR["simple_fidelity"] == "6813/8020"

old_gap = Q(1,2005)
new_gap = Q(NEAR["optimality_gap_upper"])

assert new_gap < old_gap

# --------------------------------------------------
# TEST 4: STRONGLY FRUSTRATED CONTROL
# --------------------------------------------------

strong = uniform_channel(3,Q(-1,2))

STRONG = certificate(strong)

assert STRONG["status"] == "INCONCLUSIVE"

result = {
    "checkpoint": "QN015",
    "status": "PASS",
    "compatible_baseline": BASE,
    "balanced_frustrated_channel": BAL,
    "nonzero_cycle_phase_verified": True,
    "near_compatible_channel": NEAR,
    "old_gap_upper": str(old_gap),
    "new_gap_upper": str(new_gap),
    "gap_bound_reduction_percent":
        float(100*(1-new_gap/old_gap)),
    "strong_frustration_control": STRONG
}

Path("verification.json").write_text(
    json.dumps(result,indent=2) + "\n"
)

print(json.dumps(result,indent=2))
print("\nPASS: QN015 — Geometric dual optimality certificate")
