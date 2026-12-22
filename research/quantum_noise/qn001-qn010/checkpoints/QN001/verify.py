from fractions import Fraction as Q
from pathlib import Path
import json

# Exact arithmetic in the basis (1, omega),
# where omega^3 = 1 and omega^2 = -1 - omega.

roots = (
    (Q(1), Q(0)),
    (Q(0), Q(1)),
    (Q(-1), Q(-1))
)

def channel(r):
    p = [
        (1 + 2*r) / 3,
        (1 - r) / 3,
        (1 - r) / 3
    ]

    assert all(x >= 0 for x in p)
    assert sum(p) == 1

    G = []

    for j in range(3):
        row = []

        for k in range(3):
            a = sum(
                p[m] * roots[(m*(j-k)) % 3][0]
                for m in range(3)
            )

            b = sum(
                p[m] * roots[(m*(j-k)) % 3][1]
                for m in range(3)
            )

            assert b == 0
            assert a == (1 if j == k else r)

            row.append(a)

        G.append(row)

    cycle = G[0][1] * G[1][2] * G[2][0]

    eigenvalues = [3*x for x in p]
    assert all(x >= 0 for x in eigenvalues)

    optimal_fidelity = max(p)

    k = p.index(optimal_fidelity)
    recovery = (-k) % 3

    assert p[(-recovery) % 3] == optimal_fidelity

    return {
        "matrix": [[str(x) for x in row] for row in G],
        "probabilities": [str(x) for x in p],
        "eigenvalues": [str(x) for x in eigenvalues],
        "coherence_magnitude": str(abs(r)),
        "cycle_product": str(cycle),
        "optimal_fidelity": str(optimal_fidelity),
        "optimal_fidelity_numeric": float(optimal_fidelity),
        "optimal_inverse_phase_power": recovery,
        "CPTP": True
    }

A = channel(Q(1, 2))
B = channel(Q(-1, 2))

assert A["coherence_magnitude"] == B["coherence_magnitude"]
assert A["cycle_product"] == "1/8"
assert B["cycle_product"] == "-1/8"
assert A["optimal_fidelity"] == "2/3"
assert B["optimal_fidelity"] == "1/2"

gap = Q(A["optimal_fidelity"]) - Q(B["optimal_fidelity"])
assert gap == Q(1, 6)

result = {
    "checkpoint": "QN001",
    "status": "PASS",
    "channel_A": A,
    "channel_B": B,
    "identical_pairwise_coherence_magnitude": True,
    "distinct_cycle_invariants": True,
    "optimal_fidelity_difference": str(gap)
}

Path(__file__).with_name("verification.json").write_text(
    json.dumps(result, indent=2) + "\n"
)

print(json.dumps(result, indent=2))
print("\nPASS: QN001 — Exact structural inequivalence")
