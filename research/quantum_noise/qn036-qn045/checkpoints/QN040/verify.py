from collections import defaultdict
from fractions import Fraction as F
from math import comb
from pathlib import Path
import json
import sys
import numpy as np

sys.path.insert(
    0,
    str(Path(__file__).resolve().parents[1] / "QN039")
)

from verify import (
    Q, mat, eye, dag, mul, sub, scale, diag, check
)


def dim(B):
    return len(B[0])


def nullspace(A):
    """Exact elimination over Gaussian rationals."""

    M = [list(row) for row in A]
    m, n = len(M), len(M[0])

    pivots = []
    r = 0

    for c in range(n):
        p = next(
            (j for j in range(r, m) if M[j][c] != Q()),
            None
        )

        if p is None:
            continue

        M[r], M[p] = M[p], M[r]

        z = M[r][c]
        M[r] = [
            (x*z.conj())/z.abs2()
            for x in M[r]
        ]

        for j in range(m):
            if j != r:
                z = M[j][c]

                if z != Q():
                    M[j] = [
                        x-z*y
                        for x, y in zip(M[j], M[r])
                    ]

        pivots.append(c)
        r += 1

        if r == m:
            break

    free = [
        c for c in range(n)
        if c not in pivots
    ]

    B = [
        [Q() for _ in free]
        for _ in range(n)
    ]

    for k, c in enumerate(free):
        B[c][k] = Q(1)

        for j, p in enumerate(pivots):
            B[p][k] = -M[j][c]

    return tuple(tuple(row) for row in B)


def shifted(N, lam):
    return sub(N, scale(lam, eye(len(N))))


def certified_spectrum(N):
    """
    Numerical eigenvalues propose candidates.
    Exact nullities certify the complete spectrum.
    """

    check(
        N == dag(N),
        "Non-Hermitian noise generator"
    )

    M = np.array([
        [
            complex(float(x.re), float(x.im))
            for x in row
        ]
        for row in N
    ], dtype=complex)

    candidates = sorted({
        F(float(x)).limit_denominator(4096)
        for x in np.linalg.eigvalsh(M)
    })

    spectrum = []

    for lam in candidates:
        k = dim(nullspace(shifted(N, lam)))

        if k:
            spectrum.append((lam, k))

    if sum(k for _, k in spectrum) == len(N):
        return spectrum

    return None


def summary(d, sizes):
    k = max(sizes, default=0)

    return {
        "physical_dimension": d,
        "protected_class_count": len(sizes),
        "largest_protected_dimension": k,
        "logical_qubit_capacity": (
            k.bit_length()-1 if k else 0
        ),
        "protected_qubit_exists": k >= 2,
        "exact_maximality_certified": True,
    }


def discover_dense(gens):
    """
    Discover every common scalar eigenspace,
    including for noncommuting noise generators.
    """

    d = len(gens[0])

    check(
        all(
            len(N) == d
            and all(len(row) == d for row in N)
            for N in gens
        ),
        "Generator shape mismatch"
    )

    spectra = [
        certified_spectrum(N)
        for N in gens
    ]

    if any(s is None for s in spectra):
        return {
            "status": "INCONCLUSIVE_SPECTRUM",
            "physical_dimension": d,
            "exact_maximality_certified": False,
        }

    classes = [((), eye(d))]

    for N, spectrum in zip(gens, spectra):
        refined = []

        for signature, B in classes:
            for lam, _ in spectrum:

                K = nullspace(
                    mul(shifted(N, lam), B)
                )

                if dim(K):
                    refined.append((
                        signature + (lam,),
                        mul(B, K)
                    ))

        classes = refined

    witnesses = []

    for signature, B in classes:

        stack = tuple(
            row
            for N, lam in zip(gens, signature)
            for row in shifted(N, lam)
        )

        check(
            dim(nullspace(stack)) == dim(B),
            "Incomplete intersection"
        )

        for N, lam in zip(gens, signature):
            check(
                mul(N, B) == scale(lam, B),
                "Invalid protected basis"
            )

        witnesses.append({
            "signature": [
                str(x) for x in signature
            ],
            "dimension": dim(B),
            "basis_columns": [
                [x.as_json() for x in col]
                for col in zip(*B)
            ],
        })

    return {
        "status": "CERTIFIED",

        **summary(
            d,
            [dim(B) for _, B in classes]
        ),

        "spectra": [
            [
                {
                    "eigenvalue": str(lam),
                    "multiplicity": k
                }
                for lam, k in s
            ]
            for s in spectra
        ],

        "classes": witnesses,

        "exact_constraint_crosscheck": True,

        "noncommuting_generators": any(
            mul(A, B) != mul(B, A)
            for j, A in enumerate(gens)
            for B in gens[j+1:]
        ),

        "floating_point_proposals_only": True,
    }


def discover_diagonal(gens):
    """
    Discover exact protected classes without
    constructing a dense matrix.
    """

    d = len(gens[0])

    check(
        all(len(g) == d for g in gens),
        "Generator shape mismatch"
    )

    groups = defaultdict(list)

    for index, signature in enumerate(zip(*gens)):
        groups[signature].append(index)

    check(
        sum(map(len, groups.values())) == d,
        "Incomplete partition"
    )

    best_signature, best = max(
        groups.items(),
        key=lambda item: len(item[1])
    )

    check(
        all(
            tuple(g[j] for g in gens) == best_signature
            for j in best
        ),
        "Invalid largest code"
    )

    return {
        "status": "CERTIFIED",

        **summary(
            d,
            [len(B) for B in groups.values()]
        ),

        "largest_signature": [
            str(x) for x in best_signature
        ],

        "largest_basis_indices": best,
        "generator_count": len(gens),
        "diagonal_entries_read": d*len(gens),
        "dense_matrix_constructed": False,
        "exact_partition_verified": True,
    }


def collective(n):
    return [[
        n-2*x.bit_count()
        for x in range(1 << n)
    ]]


def independent(n):
    return [
        [
            1-2*((x >> j) & 1)
            for x in range(1 << n)
        ]
        for j in range(n)
    ]


def pair_collective(n):
    check(n % 2 == 0, "Need even qubit count")

    return [
        [
            2-2*((x >> j) & 3).bit_count()
            for x in range(1 << n)
        ]
        for j in range(0, n, 2)
    ]


def main():
    results = {}

    # Discover protected geometries at increasing scale.
    for n in (2, 8, 12, 16):

        name = f"collective_{n}_qubits"

        results[name] = discover_diagonal(
            collective(n)
        )

        check(
            results[name]["largest_protected_dimension"]
            == comb(n, n//2),
            name
        )

    # Independent disturbance control.
    results["independent_8_qubits"] = discover_diagonal(
        independent(8)
    )

    check(
        results["independent_8_qubits"][
            "largest_protected_dimension"
        ] == 1,
        "Independent control"
    )

    # Multiple independently fluctuating collective pairs.
    results["pair_collective_12_qubits"] = (
        discover_diagonal(pair_collective(12))
    )

    check(
        results["pair_collective_12_qubits"][
            "largest_protected_dimension"
        ] == 64,
        "Pair collective control"
    )

    # Noncommuting noise with a protected subspace.
    N1 = diag([0, 0, 1, -1])

    N2 = mat([
        [F(2, 3), 0, 0, 0],
        [0, F(2, 3), 0, 0],
        [0, 0, 0, 1],
        [0, 0, 1, 0]
    ])

    results["noncommuting_block"] = discover_dense(
        [N1, N2]
    )

    check(
        results["noncommuting_block"][
            "noncommuting_generators"
        ],
        "Expected noncommuting noise"
    )

    check(
        results["noncommuting_block"][
            "largest_protected_dimension"
        ] == 2,
        "Noncommuting block"
    )

    # Conceal the protected geometry through a
    # complex physical coordinate transformation.
    a = F(3, 5)
    b = F(4, 5)
    i = Q(0, 1)

    U = mat([
        [a, 0, i*b, 0],
        [0, a, 0, i*b],
        [i*b, 0, a, 0],
        [0, i*b, 0, a]
    ])

    check(
        mul(dag(U), U) == eye(4),
        "Invalid basis rotation"
    )

    rotated = [
        mul(mul(U, N), dag(U))
        for N in (N1, N2)
    ]

    results["hidden_complex_geometry"] = (
        discover_dense(rotated)
    )

    check(
        results["hidden_complex_geometry"][
            "largest_protected_dimension"
        ] == 2,
        "Hidden geometry"
    )

    check(
        results["hidden_complex_geometry"][
            "protected_class_count"
        ] == 1,
        "Hidden geometry classes"
    )

    # Incompatible generators: no common scalar space.
    results["incompatible_generators"] = discover_dense([
        diag([1, -1]),
        mat([[0, 1], [1, 0]])
    ])

    check(
        results["incompatible_generators"][
            "largest_protected_dimension"
        ] == 0,
        "Incompatible control"
    )

    # Irrational spectrum: refuse unsupported certification.
    results["irrational_spectrum_control"] = discover_dense([
        mat([[1, 1], [1, -1]])
    ])

    check(
        results["irrational_spectrum_control"]["status"]
        == "INCONCLUSIVE_SPECTRUM",
        "Spectrum control"
    )

    report = {
        "checkpoint": "QN040",
        "status": "PASS",
        "cases_verified": len(results),
        "code_supplied_in_advance": False,
        "results": results,
        "scope": (
            "static passive subspaces for "
            "supplied Hermitian noise generators"
        ),
        "universal_protection_claim": False,
        "gate_closure_claim": False,
        "physical_validation_claim": False,
    }

    Path("verification.json").write_text(
        json.dumps(report, indent=2) + "\n"
    )

    for name, r in results.items():
        print(name, {
            key: r[key]
            for key in (
                "status",
                "physical_dimension",
                "protected_class_count",
                "largest_protected_dimension",
                "logical_qubit_capacity",
                "protected_qubit_exists",
                "exact_maximality_certified",
            )
            if key in r
        })

    print(
        "\nPASS: QN040 — "
        "Automatic protected geometry discovery"
    )


if __name__ == "__main__":
    main()
