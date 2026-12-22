from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import json

# The physical disturbance distribution remains fixed.
prior = [Q(1, 2), Q(1, 3), Q(1, 6)]

def certify(P):
    assert all(x >= 0 for row in P for x in row)
    assert sum(sum(row) for row in P) == 1
    assert [
        sum(row[k] for row in P)
        for k in range(len(prior))
    ] == prior

def optimum(P):
    certify(P)

    # Analytical optimum over all conditional CPTP recovery.
    upper = sum(max(row) for row in P)

    # Exact exhaustive search over conditional inverse phases.
    d = len(prior)

    achieved = max(
        sum(P[y][decision[y]] for y in range(len(P)))
        for decision in product(range(d), repeat=len(P))
    )

    assert achieved == upper
    return upper

# Complete access to the disturbance record.
complete = [
    [prior[k] if y == k else Q(0) for k in range(3)]
    for y in range(3)
]

# Classical processing of an existing record.
# T[z][y] = probability of observing z given y.
def garble(P, T):
    assert all(x >= 0 for row in T for x in row)

    assert all(
        sum(row[y] for row in T) == 1
        for y in range(len(P))
    )

    result = [
        [
            sum(
                T[z][y] * P[y][k]
                for y in range(len(P))
            )
            for k in range(len(prior))
        ]
        for z in range(len(T))
    ]

    certify(result)
    assert optimum(result) <= optimum(P)

    return result

none = garble(complete, [
    [Q(1), Q(1), Q(1)]
])

partial_A = garble(complete, [
    [Q(1), Q(1), Q(0)],
    [Q(0), Q(0), Q(1)]
])

partial_B = garble(complete, [
    [Q(1), Q(0), Q(1)],
    [Q(0), Q(1), Q(0)]
])

noisy_record = garble(complete, [
    [Q(3, 4) if z == y else Q(1, 8)
     for y in range(3)]
    for z in range(3)
])

results = {
    "no_record": optimum(none),
    "partial_record_A": optimum(partial_A),
    "partial_record_B": optimum(partial_B),
    "noisy_record": optimum(noisy_record),
    "complete_record": optimum(complete)
}

assert results["no_record"] == Q(1, 2)
assert results["partial_record_A"] == Q(2, 3)
assert results["partial_record_B"] == Q(5, 6)
assert results["noisy_record"] == Q(3, 4)
assert results["complete_record"] == 1

# Verify that discarding partial information
# returns exactly the original disturbance channel.
for P in (partial_A, partial_B, noisy_record, complete):
    assert garble(P, [[Q(1)] * len(P)]) == none

result = {
    "checkpoint": "QN006",
    "status": "PASS",
    "identical_physical_disturbance": True,
    "identical_unconditional_noise_channel": True,
    "exact_recovery_fidelities": {
        key: str(value) for key, value in results.items()
    },
    "exhaustive_inverse_phase_verification": True,
    "information_processing_monotonicity_verified": True
}

Path("verification.json").write_text(
    json.dumps(result, indent=2) + "\n"
)

print(json.dumps(result, indent=2))
print("\nPASS: QN006 — Information-dependent recoverability")
