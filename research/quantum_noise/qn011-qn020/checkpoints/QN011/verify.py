from fractions import Fraction as Q
from math import isqrt
from collections import deque
from pathlib import Path
import json

ONE = (Q(1), Q(0))
I = (Q(0), Q(1))
NEG = (Q(-1), Q(0))
NI = (Q(0), Q(-1))


def mul(a,b):
    return (
        a[0]*b[0]-a[1]*b[1],
        a[0]*b[1]+a[1]*b[0]
    )


def conj(a):
    return (a[0],-a[1])


def scale(z,w):
    return (w*z[0],w*z[1])


def magnitude(z):
    s = z[0]**2+z[1]**2

    a = isqrt(s.numerator)
    b = isqrt(s.denominator)

    assert a*a == s.numerator
    assert b*b == s.denominator

    return Q(a,b)


def recover(d,edges):
    graph = [[] for _ in range(d)]

    total_weight = Q(0)

    for i,j,z in edges:
        assert 0 <= i < j < d

        w = magnitude(z)
        assert w > 0

        phase = scale(z,1/w)

        graph[i].append((j,phase))
        graph[j].append((i,conj(phase)))

        total_weight += w

    p = [None]*d
    components = 0
    visits = 0
    tree_edges = 0

    for root in range(d):
        if p[root] is not None:
            continue

        components += 1
        p[root] = ONE

        queue = deque([root])

        while queue:
            i = queue.popleft()

            for j,phase in graph[i]:
                visits += 1

                candidate = mul(
                    conj(phase),p[i]
                )

                if p[j] is None:
                    p[j] = candidate
                    tree_edges += 1
                    queue.append(j)

    assert all(
        x*x+y*y == 1 for x,y in p
    )

    assert tree_edges == d-components
    assert visits == 2*len(edges)

    compatible = True
    coherence_sum = Q(0)

    for i,j,z in edges:
        corrected = mul(
            mul(conj(p[i]),z),
            p[j]
        )

        coherence_sum += corrected[0]

        if corrected != (magnitude(z),Q(0)):
            compatible = False

    fidelity = (
        Q(d)+2*coherence_sum
    )/d**2

    upper = (
        Q(d)+2*total_weight
    )/d**2

    gap = upper-fidelity

    assert gap >= 0

    if compatible:
        assert gap == 0

    return {
        "dimension":d,
        "nonzero_edges":len(edges),
        "connected_components":components,
        "tree_edges":tree_edges,
        "adjacency_visits":visits,
        "phase_compatible":compatible,
        "recovery_fidelity_exact":str(fidelity),
        "recovery_fidelity_numeric":float(fidelity),
        "universal_upper_bound_exact":str(upper),
        "optimality_gap_upper_exact":str(gap),
        "globally_optimal_certified":gap == 0,
        "numerical_optimizer_used":False
    }


def compatible_edges(phases,pairs,weight):
    return [
        (
            i,j,
            scale(
                mul(phases[i],conj(phases[j])),
                weight
            )
        )
        for i,j in pairs
    ]


def verify_diagonal_dominance(d,edges):
    rows = [Q(0)]*d

    for i,j,z in edges:
        w = magnitude(z)
        rows[i] += w
        rows[j] += w

    assert all(w <= 1 for w in rows)

    return True


results = {}


# Case 1: Dense compatible high-fidelity channel.
# Gamma = (1-w)I + w*u*u^dagger is PSD.

d = 4
w = Q(4,5)

phases = [
    ONE,
    I,
    NEG,
    (Q(3,5),Q(4,5))
]

assert 0 <= w <= 1

assert all(
    x*x+y*y == 1 for x,y in phases
)

pairs = [
    (i,j)
    for i in range(d)
    for j in range(i+1,d)
]

edges = compatible_edges(phases,pairs,w)

r = recover(d,edges)

assert r["globally_optimal_certified"]
assert r["recovery_fidelity_exact"] == "17/20"

r["CPTP_certificate"] = "exact rank-one mixture"

results["dense_compatible"] = r


# Case 2: Disconnected coherence geometry.

phases = [ONE,I,NEG,NI,ONE,I]

pairs = [
    (0,1),
    (1,2),
    (0,2),
    (3,4)
]

edges = compatible_edges(
    phases,pairs,Q(1,4)
)

assert verify_diagonal_dominance(6,edges)

r = recover(6,edges)

assert r["connected_components"] == 3
assert r["globally_optimal_certified"]

r["CPTP_certificate"] = "diagonal dominance"

results["disconnected_geometry"] = r


# Case 3: Large sparse coherence geometry.

d = 4096

phase_cycle = [
    ONE,
    I,
    NEG,
    NI,
    (Q(3,5),Q(4,5))
]

phases = [
    phase_cycle[i%len(phase_cycle)]
    for i in range(d)
]

pairs = [
    (i,i+1)
    for i in range(d-1)
]

edges = compatible_edges(
    phases,pairs,Q(1,4)
)

assert verify_diagonal_dominance(d,edges)

r = recover(d,edges)

assert r["globally_optimal_certified"]
assert r["nonzero_edges"] == 4095
assert r["adjacency_visits"] == 8190

r["CPTP_certificate"] = "diagonal dominance"
r["dense_matrix_constructed"] = False

results["sparse_dimension_4096"] = r


# Case 4: Frustrated cycle negative control.

edges = [
    (0,1,(Q(1,4),Q(0))),
    (1,2,(Q(1,4),Q(0))),
    (0,2,(Q(-1,4),Q(0)))
]

assert verify_diagonal_dominance(3,edges)

r = recover(3,edges)

assert not r["phase_compatible"]
assert not r["globally_optimal_certified"]

r["CPTP_certificate"] = "diagonal dominance"

results["frustrated_cycle_control"] = r


report = {
    "checkpoint":"QN011",
    "status":"PASS",
    "source_status":"reconstructed checkpoint",
    "exact_arithmetic":True,
    "results":results
}

out = Path(__file__).resolve().parent

(out/"verification.json").write_text(
    json.dumps(report,indent=2)+"\n"
)

print(json.dumps(report,indent=2))

print(
    "\nPASS: QN011 — Exact geometric phase recovery"
)
