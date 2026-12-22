from fractions import Fraction as Q
from math import isqrt
from itertools import combinations
from pathlib import Path
import json

ONE = (Q(1),Q(0))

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

def magnitude(z):
    q = norm2(z)

    a = isqrt(q.numerator)
    b = isqrt(q.denominator)

    assert a*a == q.numerator
    assert b*b == q.denominator

    return Q(a,b)

def fidelity(n,edges,phases):
    return (
        n + 2*sum(
            mul(conj(phases[i]),mul(z,phases[j]))[0]
            for i,j,z in edges
        )
    ) / Q(n*n)

def universal_upper(n,edges):
    return (
        n+2*sum(magnitude(z) for i,j,z in edges)
    ) / Q(n*n)

def certificate(n,edges):
    parent = list(range(n))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    weighted = sorted(
        [(magnitude(z),i,j,z) for i,j,z in edges],
        key=lambda x: (-x[0],x[1],x[2])
    )

    adjacency = [[] for _ in range(n)]
    tree = set()
    chord_weight = Q(0)

    # Maximum-weight spanning forest.
    for weight,i,j,z in weighted:
        a,b = find(i),find(j)

        if a == b:
            chord_weight += weight
            continue

        parent[b] = a
        tree.add((i,j))

        phase = scale(z,1/weight)

        adjacency[i].append((j,phase))
        adjacency[j].append((i,conj(phase)))

    phases = [None]*n

    for root in range(n):
        if phases[root] is not None:
            continue

        phases[root] = ONE
        stack = [root]

        while stack:
            i = stack.pop()

            for j,p in adjacency[i]:
                if phases[j] is None:
                    phases[j] = mul(phases[i],conj(p))
                    stack.append(j)

    assert all(norm2(p) == 1 for p in phases)

    # Verify complete phase alignment on tree edges.
    for i,j,z in edges:
        if (i,j) in tree:
            corrected = mul(conj(phases[i]),mul(z,phases[j]))
            assert corrected == (magnitude(z),Q(0))

    F = fidelity(n,edges,phases)
    U = universal_upper(n,edges)

    regret_bound = U-F
    forest_bound = 4*chord_weight/Q(n*n)

    assert 0 <= F <= U <= 1
    assert 0 <= regret_bound <= forest_bound

    result = {
        "simple_recovery_fidelity": str(F),
        "simple_recovery_fidelity_numeric": float(F),
        "universal_optimum_upper_bound": str(U),
        "certified_optimality_gap_upper": str(regret_bound),
        "certified_optimality_gap_upper_numeric": float(regret_bound),
        "forest_gap_upper": str(forest_bound),
        "tree_edges": len(tree),
        "off_tree_edges": len(edges)-len(tree),
        "numerical_optimizer_required": False
    }

    return result,phases

# --------------------------------------------------
# TEST 1: EXACTLY COMPATIBLE HIGH-FIDELITY CHANNEL
# --------------------------------------------------

n = 4
r = Q(4,5)

# Convex combination (1-r) I + r 11^T is PSD.
base = [(i,j,(r,Q(0))) for i,j in combinations(range(n),2)]

phase_labels = [
    ONE,
    (Q(0),Q(1)),
    (Q(-1),Q(0)),
    (Q(3,5),Q(4,5))
]

compatible = [
    (
        i,j,
        mul(mul(phase_labels[i],z),conj(phase_labels[j]))
    )
    for i,j,z in base
]

C,_ = certificate(n,compatible)

assert C["simple_recovery_fidelity"] == "17/20"
assert C["certified_optimality_gap_upper"] == "0"

# --------------------------------------------------
# TEST 2: NEAR-COMPATIBLE HIGH-FIDELITY CHANNEL
# --------------------------------------------------

# Exact unit phase obtained from the rational
# unit-circle parameter t = 1/20.
eta = (Q(399,401),Q(40,401))

assert norm2(eta) == 1

near = [
    (i,j,scale(eta,r) if (i,j)==(2,3) else z)
    for i,j,z in base
]

# PSD certificate:
# base minimum eigenvalue = 1-r.
# The two-entry Hermitian perturbation has
# spectral norm equal to the magnitude of its edge.
delta = (r*(eta[0]-1), r*eta[1])

assert norm2(delta) < (1-r)**2

N,near_phases = certificate(n,near)

assert N["universal_optimum_upper_bound"] == "17/20"
assert N["certified_optimality_gap_upper"] == "1/2005"

# --------------------------------------------------
# TEST 3: ROBUSTNESS TO MEASUREMENT UNCERTAINTY
# --------------------------------------------------

eps = Q(1,10000)

F_est = Q(N["simple_recovery_fidelity"])
U_est = Q(N["universal_optimum_upper_bound"])

# Every off-diagonal entry may differ by eps.
# This includes simultaneous independent uncertainty.
pairs = n*(n-1)//2
fidelity_uncertainty = 2*pairs*eps/Q(n*n)

robust_lower = F_est-fidelity_uncertainty
robust_upper = min(Q(1),U_est+fidelity_uncertainty)
robust_gap = robust_upper-robust_lower

# Exact perturbed physical channel as a control.
actual = [
    (i,j,scale(eta,r+eps) if (i,j)==(2,3) else z)
    for i,j,z in base
]

actual_delta = (
    (r+eps)*eta[0]-r,
    (r+eps)*eta[1]
)

assert norm2(actual_delta) < (1-r)**2

F_actual = fidelity(n,actual,near_phases)
U_actual = universal_upper(n,actual)

assert F_actual >= robust_lower
assert U_actual <= robust_upper
assert U_actual-F_actual <= robust_gap

# --------------------------------------------------
# TEST 4: WEAK FRUSTRATED CYCLE
# --------------------------------------------------

weak_cycle = [
    (0,1,(Q(1,4),Q(0))),
    (1,2,(Q(1,4),Q(0))),
    (2,3,(Q(1,4),Q(0))),
    (0,3,(Q(-1,1000),Q(0)))
]

# Exact diagonal-dominance PSD certificate.
for i in range(4):
    radius = sum(
        magnitude(z)
        for a,b,z in weak_cycle
        if i in (a,b)
    )
    assert radius < 1

W,_ = certificate(4,weak_cycle)

assert W["certified_optimality_gap_upper"] == "1/4000"
assert W["forest_gap_upper"] == "1/4000"

# --------------------------------------------------
# TEST 5: STRONGLY FRUSTRATED QN001 CONTROL
# --------------------------------------------------

frustrated = [
    (i,j,(Q(-1,2),Q(0)))
    for i,j in combinations(range(3),2)
]

S,_ = certificate(3,frustrated)

# QN001 established the exact optimum of 1/2.
assert Q(S["simple_recovery_fidelity"]) <= Q(1,2)
assert Q(S["universal_optimum_upper_bound"]) >= Q(1,2)

result = {
    "checkpoint": "QN014",
    "status": "PASS",
    "exact_arithmetic": True,
    "compatible_high_fidelity": C,
    "near_compatible_high_fidelity": N,
    "measurement_uncertainty": {
        "entrywise_absolute_radius": str(eps),
        "guaranteed_fidelity_lower": str(robust_lower),
        "guaranteed_fidelity_lower_numeric": float(robust_lower),
        "guaranteed_gap_upper": str(robust_gap),
        "guaranteed_gap_upper_numeric": float(robust_gap)
    },
    "weak_frustrated_cycle": W,
    "strongly_frustrated_control": S
}

Path("verification.json").write_text(
    json.dumps(result,indent=2) + "\n"
)

print(json.dumps(result,indent=2))
print("\nPASS: QN014 — Certified near-optimal geometric recovery")
