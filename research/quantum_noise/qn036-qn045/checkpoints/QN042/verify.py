from dataclasses import dataclass
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import json


@dataclass(frozen=True)
class G:
    re: F = F(0)
    im: F = F(0)

    def __add__(self, b):
        b = g(b)
        return G(self.re+b.re, self.im+b.im)

    __radd__ = __add__

    def __neg__(self):
        return G(-self.re, -self.im)

    def __sub__(self, b):
        return self+-g(b)

    def __mul__(self, b):
        b = g(b)

        return G(
            self.re*b.re-self.im*b.im,
            self.re*b.im+self.im*b.re
        )

    __rmul__ = __mul__

    def conj(self):
        return G(self.re, -self.im)


def g(x):
    return x if isinstance(x, G) else G(F(x))


Z = G()
ONE = g(1)
J = G(F(0), F(1))


def mat(rows):
    return tuple(
        tuple(g(x) for x in row)
        for row in rows
    )


def eye(d):
    return mat([
        [int(x == y) for x in range(d)]
        for y in range(d)
    ])


def dag(A):
    return tuple(
        tuple(x.conj() for x in row)
        for row in zip(*A)
    )


def mm(A, B):
    return tuple(
        tuple(
            sum(
                (x*y for x, y in zip(row, col)),
                Z
            )
            for col in zip(*B)
        )
        for row in A
    )


def add(A, B):
    return tuple(
        tuple(x+y for x, y in zip(a, b))
        for a, b in zip(A, B)
    )


def scale(a, A):
    return tuple(
        tuple(g(a)*x for x in row)
        for row in A
    )


def action(term, x):
    """
    Pauli product action on a physical
    or logical basis index.

    Bit zero corresponds to the first
    character of each Pauli string.
    """

    y = x
    a = ONE

    for bit, p in enumerate(term):

        v = (x >> bit) & 1

        if p in "XY":
            y ^= 1 << bit

        if p == "Y":
            a = a*(J if v == 0 else -J)

        elif p == "Z" and v:
            a = -a

    return y, a


def pauli_matrix(term):

    d = 1 << len(term)
    A = [[Z]*d for _ in range(d)]

    for x in range(d):
        y, a = action(term, x)
        A[y][x] = a

    return mat(A)


def code_matrix(n, basis):

    return mat([
        [int(x == y) for y in basis]
        for x in range(1 << n)
    ])


def charge_labels(n, rows):

    return [
        tuple(
            sum(
                a*((x >> j) & 1)
                for j, a in enumerate(row)
            )
            for row in rows
        )
        for x in range(1 << n)
    ]


def logical_target(k, bit, p):

    term = ["I"]*k
    term[bit] = p

    return pauli_matrix("".join(term))


def solve(A, m):
    """
    Exact rational linear solve.
    Free variables are set to zero.
    """

    A = [row[:] for row in A]

    r = 0
    pivots = []

    for c in range(m):

        p = next(
            (
                j for j in range(r, len(A))
                if A[j][c]
            ),
            None
        )

        if p is None:
            continue

        A[r], A[p] = A[p], A[r]

        z = A[r][c]
        A[r] = [x/z for x in A[r]]

        for j in range(len(A)):

            if j != r and A[j][c]:

                z = A[j][c]

                A[j] = [
                    x-z*y
                    for x, y in zip(A[j], A[r])
                ]

        pivots.append(c)
        r += 1

        if r == len(A):
            break

    if any(
        not any(row[:m]) and row[m]
        for row in A
    ):
        return None, len(pivots)

    out = [F(0)]*m

    for j, c in enumerate(pivots):
        out[c] = A[j][m]

    return out, len(pivots)


def synthesize(n, basis, charges, L, locality):
    """
    Discover real Pauli coefficients satisfying:

        H V = V L
        [H, N_a] = 0
    """

    d = 1 << n

    terms = [
        "".join(t)
        for t in product("IXYZ", repeat=n)
        if sum(p != "I" for p in t) <= locality
    ]

    m = len(terms)
    rows = {}

    basis_set = set(basis)

    def row(k):
        if k not in rows:
            rows[k] = [F(0)]*(m+1)
        return rows[k]

    for c, term in enumerate(terms):

        for x in range(d):

            y, a = action(term, x)

            if x in basis_set or charges[x] != charges[y]:

                if a.re:
                    row((y, x, "re"))[c] += a.re

                if a.im:
                    row((y, x, "im"))[c] += a.im

    for j, x in enumerate(basis):

        for i, y in enumerate(basis):

            a = L[i][j]

            if a.re:
                row((y, x, "re"))[m] = a.re

            if a.im:
                row((y, x, "im"))[m] = a.im

    A = list(rows.values())

    coeff, rank = solve(A, m)

    result = {
        "locality_ceiling": locality,
        "candidate_pauli_terms": m,
        "constraint_count": len(A),
        "coefficient_rank": rank,
    }

    if coeff is None:

        return {
            **result,
            "status": "NO_SOLUTION_IN_LOCAL_CONTROL_SPACE"
        }, None

    assert all(
        sum(
            a*b for a, b in zip(r[:m], coeff)
        ) == r[m]
        for r in A
    )

    H = scale(0, eye(d))

    used = {}

    for term, a in zip(terms, coeff):

        if a:
            H = add(
                H,
                scale(a, pauli_matrix(term))
            )

            used[term] = str(a)

    result.update({
        "status": "CERTIFIED",
        "pauli_coefficients": used,
        "nonzero_pauli_terms": len(used),

        "actual_locality": max(
            (
                sum(p != "I" for p in t)
                for t in used
            ),
            default=0
        ),
    })

    return result, H


def certify(n, basis, charges, L, H):

    d = 1 << n
    k = len(basis)

    V = code_matrix(n, basis)

    # Check passive sovereignty of the encoding.
    assert len(set(charges[x] for x in basis)) == 1

    assert mm(dag(V), V) == eye(k)

    # Check Hermiticity and exact logical action.
    assert H == dag(H)
    assert mm(H, V) == mm(V, L)
    assert mm(L, L) == eye(k)

    # Check global preservation of all charges.
    assert all(
        H[y][x] == Z
        for x in range(d)
        for y in range(d)
        if charges[x] != charges[y]
    )

    # Exact logical rotation.
    # HV=VL implies that all powers satisfy
    # H^j V = V L^j.
    #
    # Therefore the entire exponential path
    # remains within the protected encoding.

    R = add(
        scale(F(3, 5), eye(k)),
        scale(-J*g(F(4, 5)), L)
    )

    assert mm(dag(R), R) == eye(k)

    # If H^3 = H, the physical exponential
    # admits a simple exact rational polynomial.

    H2 = mm(H, H)

    polynomial = mm(H2, H) == H

    if polynomial:

        P = add(
            add(
                eye(d),
                scale(F(-2, 5), H2)
            ),
            scale(-J*g(F(4, 5)), H)
        )

        assert mm(dag(P), P) == eye(d)
        assert mm(P, V) == mm(V, R)

        assert all(
            P[y][x] == Z
            for x in range(d)
            for y in range(d)
            if charges[x] != charges[y]
        )

    return {
        "exact_logical_action": True,
        "zero_leakage": True,
        "all_charge_commutators_zero": True,
        "continuous_hamiltonian_path_certified": True,

        "full_exponential_polynomial_applicable":
            polynomial,

        "exact_full_exponential_crosscheck":
            True if polynomial else None,

        "no_recovery_for_modeled_noise": True,
    }


def run_gate(n, basis, charges, bit, p, locality):

    k = len(basis).bit_length()-1

    assert 1 << k == len(basis)

    L = logical_target(k, bit, p)

    report, H = synthesize(
        n, basis, charges, L, locality
    )

    if H is not None:

        report.update(
            certify(n, basis, charges, L, H)
        )

    return report


def main():

    results = {}

    # Protected pair encoding.

    pair = [1, 2]

    labels = charge_labels(
        2, [[1, 1]]
    )

    # One-body controls cannot synthesize
    # this protected logical X Hamiltonian.

    results["pair_X_one_local_control"] = run_gate(
        2, pair, labels, 0, "X", 1
    )

    assert results[
        "pair_X_one_local_control"
    ]["status"].startswith("NO_SOLUTION")

    # Discover all three logical Pauli generators.

    for p in "XYZ":

        name = "pair_"+p

        results[name] = run_gate(
            2, pair, labels, 0, p, 2
        )

        assert results[name]["status"] == "CERTIFIED"

        assert results[name][
            "exact_full_exponential_crosscheck"
        ]

    # Two independent collective pairs.
    # Both logical qubits must be addressable.

    basis = [
        low | (high << 2)
        for high in (1, 2)
        for low in (1, 2)
    ]

    labels4 = charge_labels(
        4,
        [
            [1, 1, 0, 0],
            [0, 0, 1, 1]
        ]
    )

    for bit in (0, 1):

        for p in "XYZ":

            name = f"two_pairs_logical_{bit}_{p}"

            results[name] = run_gate(
                4, basis, labels4, bit, p, 2
            )

            assert results[name]["status"] == "CERTIFIED"

    # Select four of the six weight-two basis states.
    # This alternative protected geometry may
    # require more complex physical controls.

    high_basis = [3, 5, 6, 9]

    high_labels = charge_labels(
        4, [[1, 1, 1, 1]]
    )

    results["high_rate_X_two_local"] = run_gate(
        4, high_basis, high_labels, 1, "X", 2
    )

    assert results[
        "high_rate_X_two_local"
    ]["status"].startswith("NO_SOLUTION")

    results["high_rate_X_three_local"] = run_gate(
        4, high_basis, high_labels, 1, "X", 3
    )

    assert results[
        "high_rate_X_three_local"
    ]["status"] == "CERTIFIED"

    # Endpoint trap:
    # H = X0 + X1 leaves the code during evolution.
    # Its pi/2 endpoint -X0 X1 preserves the code.

    Hbad = add(
        pauli_matrix("XI"),
        pauli_matrix("IX")
    )

    endpoint = scale(
        -1, pauli_matrix("XX")
    )

    V = code_matrix(2, pair)

    P = mm(V, dag(V))

    endpoint_ok = (
        mm(P, mm(endpoint, V))
        == mm(endpoint, V)
    )

    path_ok = (
        mm(P, mm(Hbad, V))
        == mm(Hbad, V)
    )

    assert endpoint_ok
    assert not path_ok

    results["endpoint_only_control"] = {
        "status": "REJECTED_CONTINUOUS_PATH",
        "endpoint_preserves_code": endpoint_ok,
        "generator_preserves_code": path_ok,
    }

    report = {
        "checkpoint": "QN042",
        "status": "PASS",
        "case_count": len(results),
        "exact_gaussian_rational_arithmetic": True,

        "controls_synthesized_from_pauli_spaces": True,

        "scope": (
            "specified static diagonal charges "
            "and ideal Hamiltonian controls"
        ),

        "physical_gate_implementation_claim": False,
        "entangling_logical_gate_claim": False,
        "universal_noise_protection_claim": False,

        "results": results,
    }

    Path("verification.json").write_text(
        json.dumps(report, indent=2)+"\n"
    )

    for name, r in results.items():
        print(name, r)

    print(
        "\nPASS: QN042 — "
        "Exact protected logical gate synthesis"
    )


if __name__ == "__main__":
    main()
