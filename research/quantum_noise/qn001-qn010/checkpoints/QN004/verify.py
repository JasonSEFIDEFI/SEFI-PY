from fractions import Fraction as Q
from itertools import product, combinations
from pathlib import Path
import json

def marginal(law, indices):
    result = {}

    for bits, p in law.items():
        key = tuple(bits[i] for i in indices)
        result[key] = result.get(key, Q(0)) + p

    return result

def coherence(law, indices):
    return sum(
        p * (-1)**sum(bits[i] for i in indices)
        for bits, p in law.items()
    )

def certify(law):
    assert all(p >= 0 for p in law.values())
    assert sum(law.values()) == 1

# Part A: identical marginal error probabilities,
# distinct two-step temporal correlations.

p = Q(1, 4)

def two_step(q):
    law = {
        (0, 0): 1-2*p+q,
        (0, 1): p-q,
        (1, 0): p-q,
        (1, 1): q
    }
    certify(law)
    return law

laws = {
    "independent": two_step(p*p),
    "persistent": two_step(p),
    "mutually_exclusive": two_step(Q(0))
}

for law in laws.values():
    assert marginal(law, [0]) == {(0,): 1-p, (1,): p}
    assert marginal(law, [1]) == {(0,): 1-p, (1,): p}
    assert coherence(law, [0]) == Q(1, 2)
    assert coherence(law, [1]) == Q(1, 2)

assert coherence(laws["independent"], [0, 1]) == Q(1, 4)
assert coherence(laws["persistent"], [0, 1]) == 1
assert coherence(laws["mutually_exclusive"], [0, 1]) == 0

# Part B: higher-order correlations invisible
# to every proper-subset marginal.

def parity_law(n, eta):
    law = {
        bits: Q(1, 2**n) * (1 + eta*(-1)**sum(bits))
        for bits in product((0, 1), repeat=n)
    }
    certify(law)
    return law

higher_order = []

for n in range(3, 9):
    independent = parity_law(n, Q(0))
    even = parity_law(n, Q(1))
    odd = parity_law(n, Q(-1))

    comparisons = 0

    for size in range(1, n):
        for subset in combinations(range(n), size):
            assert marginal(independent, subset) == marginal(even, subset)
            assert marginal(independent, subset) == marginal(odd, subset)
            comparisons += 1

    all_steps = list(range(n))

    assert coherence(independent, all_steps) == 0
    assert coherence(even, all_steps) == 1
    assert coherence(odd, all_steps) == -1

    higher_order.append({
        "intervals": n,
        "proper_subsets_verified": comparisons,
        "independent_coherence": "0",
        "even_parity_coherence": "1",
        "odd_parity_coherence": "-1"
    })

result = {
    "checkpoint": "QN004",
    "status": "PASS",
    "exact_arithmetic": True,
    "identical_single_interval_marginals": True,
    "two_interval_coherence": {
        name: str(coherence(law, [0, 1]))
        for name, law in laws.items()
    },
    "higher_order_results": higher_order
}

Path("verification.json").write_text(
    json.dumps(result, indent=2) + "\n"
)

print(json.dumps(result, indent=2))
print("\nPASS: QN004 — Temporal noise inequivalence")
