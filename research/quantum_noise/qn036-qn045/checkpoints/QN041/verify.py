from collections import Counter
from math import comb, prod
from pathlib import Path
from random import Random
import json


class BudgetExceeded(Exception):
    pass


def plus(a, b):
    return tuple(x+y for x, y in zip(a, b))


def minus(a, b):
    return tuple(x-y for x, y in zip(a, b))


def signature(W, x):
    return tuple(
        sum(
            a*((x >> j) & 1)
            for j, a in enumerate(row)
        )
        for row in W
    )


def components(W):
    """
    Factor variables by shared support
    of the integer charge rows.
    """

    n = len(W[0])
    parent = list(range(n))

    def root(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    supports = [
        [j for j, a in enumerate(row) if a]
        for row in W
    ]

    for support in supports:
        for j in support[1:]:
            parent[root(j)] = root(support[0])

    groups = {}

    for j in range(n):
        groups.setdefault(root(j), []).append(j)

    rows = {r: [] for r in groups}

    for i, support in enumerate(supports):
        if support:
            r = root(support[0])

            assert all(
                root(j) == r
                for j in support
            )

            rows[r].append(i)

    return [
        (positions, rows[r])
        for r, positions in groups.items()
    ]


def make_block(W, positions, rows, budget):
    """
    Count every geometric charge sector
    using exact suffix recurrence.
    """

    n = len(positions)

    weights = [
        tuple(W[i][j] for i in rows)
        for j in positions
    ]

    zero = (0,)*len(rows)

    suffix = [None]*(n+1)
    suffix[n] = {zero: 1}

    cells = 1

    if cells > budget:
        raise BudgetExceeded

    for j in range(n-1, -1, -1):
        table = {}

        for s, count in suffix[j+1].items():

            for t in (s, plus(s, weights[j])):

                table[t] = table.get(t, 0) + count

                if cells+len(table) > budget:
                    raise BudgetExceeded

        assert sum(table.values()) == 1 << (n-j)

        suffix[j] = table
        cells += len(table)

    target = min(
        suffix[0],
        key=lambda s: (-suffix[0][s], s)
    )

    return {
        "positions": positions,
        "rows": rows,
        "weights": weights,
        "zero": zero,
        "suffix": suffix,
        "target": target,
        "size": suffix[0][target],
        "sector_count": len(suffix[0]),
        "cells": cells,
    }


def unrank_block(B, r):
    if not 0 <= r < B["size"]:
        raise ValueError("Rank outside sector")

    remain = B["target"]
    bits = []

    for j, w in enumerate(B["weights"]):

        tail = B["suffix"][j+1]
        c0 = tail.get(remain, 0)

        if r < c0:
            bits.append(0)

        else:
            bits.append(1)
            r -= c0
            remain = minus(remain, w)

        assert r < tail.get(remain, 0)

    assert r == 0
    assert remain == B["zero"]

    return bits


def rank_block(B, bits):

    remain = B["target"]
    r = 0

    for j, (bit, w) in enumerate(
        zip(bits, B["weights"])
    ):

        tail = B["suffix"][j+1]

        if bit:
            r += tail.get(remain, 0)
            remain = minus(remain, w)

        if tail.get(remain, 0) == 0:
            raise ValueError(
                "State outside protected sector"
            )

    assert remain == B["zero"]
    assert r < B["size"]

    return r


def discover(W, budget=300000):
    """
    Discover the maximum joint charge sector.
    Factor independent geometric components.
    """

    n = len(W[0])

    assert W and n
    assert all(len(row) == n for row in W)

    assert all(
        type(a) is int
        for row in W
        for a in row
    )

    blocks = []
    used = 0

    for positions, rows in components(W):

        B = make_block(
            W,
            positions,
            rows,
            budget-used
        )

        used += B["cells"]
        blocks.append(B)

    target = [0]*len(W)

    for B in blocks:
        for i, s in zip(B["rows"], B["target"]):
            target[i] = s

    largest = prod(
        B["size"]
        for B in blocks
    )

    count = prod(
        B["sector_count"]
        for B in blocks
    )

    assert prod(
        sum(B["suffix"][0].values())
        for B in blocks
    ) == 1 << n

    return {
        "n": n,
        "blocks": blocks,
        "target": tuple(target),
        "size": largest,
        "sector_count": count,
        "qubits": largest.bit_length()-1,
        "cells": used,
    }


def encode(D, r, logical_only=True):

    bound = (
        1 << D["qubits"]
        if logical_only
        else D["size"]
    )

    if not 0 <= r < bound:
        raise ValueError("Rank outside available code")

    x = 0

    for B in D["blocks"]:

        r, digit = divmod(r, B["size"])

        for j, bit in zip(
            B["positions"],
            unrank_block(B, digit)
        ):
            x |= bit << j

    assert r == 0

    return x


def decode(D, x, logical_only=True):

    if not 0 <= x < 1 << D["n"]:
        raise ValueError("Invalid physical basis index")

    r = 0
    multiplier = 1

    for B in D["blocks"]:

        bits = [
            (x >> j) & 1
            for j in B["positions"]
        ]

        r += multiplier*rank_block(B, bits)
        multiplier *= B["size"]

    if logical_only and r >= 1 << D["qubits"]:
        raise ValueError(
            "Outside selected binary logical subspace"
        )

    return r


def rejects(fn):
    try:
        fn()
    except ValueError:
        return True
    return False


def test_case(W, expected=None, budget=300000):

    try:
        D = discover(W, budget)

    except BudgetExceeded:
        return {
            "status": "FALLBACK_REQUIRED",
            "reason": "Exact counting budget exceeded",
            "exact_maximality_certified": False,
        }

    n = D["n"]
    size = D["size"]
    k = D["qubits"]

    if expected is not None:
        assert size == expected

    rng = Random(41)

    ranks = sorted(
        {0, size-1, size//2}
        | {rng.randrange(size) for _ in range(20)}
    )

    for r in ranks:

        x = encode(D, r, logical_only=False)

        assert signature(W, x) == D["target"]

        assert decode(
            D, x, logical_only=False
        ) == r

    bound = 1 << k

    for r in {0, bound-1, bound//2}:
        assert decode(D, encode(D, r)) == r

    assert rejects(lambda: encode(D, bound))

    if size > bound:
        assert rejects(
            lambda: decode(
                D, encode(D, bound, False)
            )
        )

    exhaustive = n <= 12
    outside_rejected = None

    if exhaustive:

        counts = Counter(
            signature(W, x)
            for x in range(1 << n)
        )

        assert max(counts.values()) == size
        assert len(counts) == D["sector_count"]
        assert counts[D["target"]] == size

        enumerated = {
            x for x in range(1 << n)
            if signature(W, x) == D["target"]
        }

        discovered = {
            encode(D, r, False)
            for r in range(size)
        }

        assert discovered == enumerated

        assert all(
            decode(D, encode(D, r, False), False) == r
            for r in range(size)
        )

        outside = next(
            (
                x for x in range(1 << n)
                if x not in enumerated
            ),
            None
        )

        if outside is not None:
            outside_rejected = rejects(
                lambda: decode(D, outside, False)
            )

            assert outside_rejected

    return {
        "status": "CERTIFIED",
        "physical_qubits": n,
        "physical_dimension": str(1 << n),
        "noise_generator_count": len(W),

        "independent_support_components": len(
            D["blocks"]
        ),

        "geometric_sector_count": str(
            D["sector_count"]
        ),

        "largest_protected_dimension": str(size),
        "logical_qubit_capacity": k,
        "physical_qubits_minus_logical_qubits": n-k,
        "optimal_charge_signature": list(D["target"]),
        "counting_table_entries": D["cells"],
        "rank_unrank_cases": len(ranks),
        "exhaustive_small_crosscheck": exhaustive,
        "outside_sector_rejected": outside_rejected,
        "exact_maximality_certified": True,
        "discovery_enumerates_physical_basis": False,
        "dense_matrix_constructed": False,
        "quantum_encoding_circuit_implemented": False,
    }


def pair_rows(n):
    assert n % 2 == 0

    return [
        [
            int(j//2 == i)
            for j in range(n)
        ]
        for i in range(n//2)
    ]


def independent_rows(n):

    return [
        [int(i == j) for j in range(n)]
        for i in range(n)
    ]


def main():

    results = {}

    # Scale without enumerating physical basis states.

    for n in (2, 8, 16, 64, 128, 256, 512):

        results[f"collective_{n}"] = test_case(
            [[1]*n],
            comb(n, n//2)
        )

    # Factor independent collective geometries.

    results["pair_collective_12"] = test_case(
        pair_rows(12),
        64
    )

    results["pair_collective_128"] = test_case(
        pair_rows(128),
        1 << 64
    )

    # Independent noise removes passive qubit capacity.

    results["independent_8"] = test_case(
        independent_rows(8),
        1
    )

    results["independent_128"] = test_case(
        independent_rows(128),
        1
    )

    # Information can also occupy unaffected variables.

    results["isolated_free_bits"] = test_case(
        [[1, 1]+[0]*6],
        128
    )

    # Discover geometry under multiple overlapping charges.

    results["overlapping_weighted_generators"] = test_case([
        [1+j%3 for j in range(12)],
        [(-1)**j*(1+j%2) for j in range(12)],
        [int(j%3 == 0) for j in range(12)],
    ])

    results["independent_despite_collective"] = test_case(
        [[1]*8]+independent_rows(8),
        1
    )

    assert all(
        r["status"] == "CERTIFIED"
        for r in results.values()
    )

    # Refuse to certify when exact counting exceeds budget.

    results["counting_budget_control"] = test_case(
        [[1 << j for j in range(24)]],
        budget=20000
    )

    assert (
        results["counting_budget_control"]["status"]
        == "FALLBACK_REQUIRED"
    )

    report = {
        "checkpoint": "QN041",
        "status": "PASS",
        "cases_verified": len(results),
        "exact_integer_arithmetic": True,
        "scope": (
            "static scalar protected subspaces "
            "for additive diagonal integer charges"
        ),
        "physical_validation_claim": False,
        "gate_closure_claim": False,
        "quantum_encoding_circuit_claim": False,
        "results": results,
    }

    Path("verification.json").write_text(
        json.dumps(report, indent=2)+"\n"
    )

    for name, r in results.items():

        print(name, {
            key: r[key]
            for key in (
                "status",
                "physical_qubits",
                "independent_support_components",
                "logical_qubit_capacity",
                "counting_table_entries",
                "exhaustive_small_crosscheck",
                "exact_maximality_certified",
            )
            if key in r
        })

    print(
        "\nPASS: QN041 — "
        "Exact geometric capacity and implicit encoding"
    )


if __name__ == "__main__":
    main()
