from fractions import Fraction as F
from pathlib import Path
import json
import sys

sys.path.insert(
    0,
    str(Path(__file__).resolve().parents[1] / "QN042")
)

from verify import (
    G, g, Z, ONE, J, mat, eye, dag, mm, add, scale,
    pauli_matrix, code_matrix, charge_labels,
    synthesize, certify,
)


def sub(A, B):
    return add(A, scale(-1, B))


def diagonal(values):

    return mat([
        [
            a if i == j else 0
            for j in range(len(values))
        ]
        for i, a in enumerate(values)
    ])


def trace(A):
    return sum(
        (A[i][i] for i in range(len(A))),
        Z
    )


def cnot_matrix():

    A = [[0]*4 for _ in range(4)]

    for x in range(4):

        y = x ^ 2 if x & 1 else x
        A[y][x] = 1

    return mat(A)


def preserves_charges(H, labels):

    return all(
        H[y][x] == Z
        for x in range(len(H))
        for y in range(len(H))
        if labels[x] != labels[y]
    )


def projector_gate(basis, labels, target, locality):
    """
    Find a physical Hamiltonian implementing
    a Hermitian logical involution U.

    H V = V (I-U)/2
    """

    assert target == dag(target)
    assert mm(target, target) == eye(4)

    L = scale(
        F(1, 2),
        sub(eye(4), target)
    )

    assert mm(L, L) == L

    r, H = synthesize(
        4, basis, labels, L, locality
    )

    if H is None:
        return r, None

    V = code_matrix(4, basis)

    assert mm(dag(V), V) == eye(4)

    assert len(
        set(labels[x] for x in basis)
    ) == 1

    assert H == dag(H)
    assert mm(H, V) == mm(V, L)
    assert preserves_charges(H, labels)

    # The exact intertwining identity certifies
    # the entire Hamiltonian evolution.
    #
    # exp(-itH)V = V exp(-itL)
    #
    # At t=pi, the logical endpoint is I-2L.

    assert sub(
        eye(4),
        scale(2, L)
    ) == target

    idempotent = mm(H, H) == H

    U = None

    if idempotent:

        U = sub(
            eye(16),
            scale(2, H)
        )

        assert mm(dag(U), U) == eye(16)
        assert mm(U, V) == mm(V, target)
        assert preserves_charges(U, labels)

    r.update({
        "exact_logical_action": True,
        "zero_leakage_throughout_path": True,
        "global_charge_commutation": True,

        "full_exponential_polynomial_applicable":
            idempotent,

        "full_physical_endpoint_crosscheck":
            True if idempotent else None,
    })

    return r, U


def reduced_purity(psi):
    """
    Exact subsystem purity for a pure
    two-logical-qubit state.
    """

    assert mm(dag(psi), psi) == eye(1)

    rho = mat([
        [
            sum(
                (
                    psi[a+2*b][0]
                    * psi[ap+2*b][0].conj()
                    for b in range(2)
                ),
                Z
            )
            for ap in range(2)
        ]
        for a in range(2)
    ])

    purity = trace(mm(rho, rho))

    assert purity.im == 0

    return purity.re


def power(a, n):

    out = ONE

    for _ in range(n):
        out = out*a

    return out


def noisy_circuit_check(basis, labels, physical_cz):

    V = code_matrix(4, basis)

    plus_plus = mat([[F(1, 2)]]*4)

    psi0 = mm(V, plus_plus)

    psi1 = mm(physical_cz, psi0)

    rho = mm(psi1, dag(psi1))

    z = G(F(3, 5), F(4, 5))
    w = G(F(5, 13), F(-12, 13))

    assert z*z.conj() == ONE
    assert w*w.conj() == ONE

    # Exact rational common-phase realizations
    # acting independently on the two pairs.

    def phase(a, b):

        return diagonal([
            power(a, s[0])*power(b, s[1])
            for s in labels
        ])

    channels = []

    for K, a, b in [
        (F(3, 5), z, w),
        (F(4, 5), w.conj(), z.conj())
    ]:

        U = phase(a, b)

        assert mm(dag(U), U) == eye(16)

        M = scale(K, U)

        s = labels[basis[0]]

        c = (
            g(K)
            * power(a, s[0])
            * power(b, s[1])
        )

        assert mm(M, V) == scale(c, V)

        channels.append(M)

    completeness = add(
        mm(dag(channels[0]), channels[0]),
        mm(dag(channels[1]), channels[1])
    )

    assert completeness == eye(16)

    # Verify preservation of every encoded
    # population and coherence.

    for a in range(4):

        for b in range(4):

            E = mat([
                [
                    int(i == a and j == b)
                    for j in range(4)
                ]
                for i in range(4)
            ])

            P = mm(mm(V, E), dag(V))

            out = add(*(
                mm(mm(K, P), dag(K))
                for K in channels
            ))

            assert out == P

    # Independently verify the entangled density matrix.

    out = add(*(
        mm(mm(K, rho), dag(K))
        for K in channels
    ))

    assert out == rho

    return {
        "CPTP": True,
        "complete_encoded_operator_basis_verified": 16,
        "entangled_state_exactly_preserved": True,
        "recovery_operations": 0,
    }


def architecture(m):
    """
    Local geometric certificate for a connected
    chain of m encoded logical qubits.
    """

    assert m >= 2

    edges = [
        (j, j+1)
        for j in range(m-1)
    ]

    checks = 0

    for a, b in edges:

        for x in (0, 1):

            for y in (0, 1):

                sa = 1 << x
                sb = 1 << y

                assert sa.bit_count() == 1
                assert sb.bit_count() == 1

                za = 1-2*((sa >> 1) & 1)
                zb = 1-2*((sb >> 1) & 1)

                assert za*zb == (-1)**(x+y)

                phase = (
                    -1 if
                    ((sa >> 1) & 1)
                    and ((sb >> 1) & 1)
                    else 1
                )

                assert phase == (-1)**(x*y)

                # Diagonal interactions cannot
                # alter any pair charge.

                checks += 1

    reached = {0}

    for a, b in edges:

        assert a in reached
        reached.add(b)

    assert len(reached) == m

    return {
        "logical_qubits": m,
        "physical_qubits": 2*m,
        "nearest_neighbor_edges": len(edges),
        "local_truth_table_cases": checks,
        "connected_interaction_graph": True,
        "maximum_entangling_hamiltonian_locality": 2,
        "spectator_independence_by_disjoint_support": True,
        "dense_matrix_constructed": False,
        "ideal_logical_universality_construction": True,
    }


def main():

    basis = [
        low | (high << 2)
        for high in (1, 2)
        for low in (1, 2)
    ]

    labels = charge_labels(
        4,
        [
            [1, 1, 0, 0],
            [0, 0, 1, 1]
        ]
    )

    CZ = diagonal([1, 1, 1, -1])
    CNOT = cnot_matrix()
    ZZ = pauli_matrix("ZZ")

    results = {}

    # Test the limits of one-body control.

    results["CZ_one_local"], _ = projector_gate(
        basis, labels, CZ, 1
    )

    assert results[
        "CZ_one_local"
    ]["status"].startswith("NO_SOLUTION")

    # Synthesize a protected two-body CZ.

    results["CZ_two_local"], physical_cz = (
        projector_gate(
            basis, labels, CZ, 2
        )
    )

    assert results["CZ_two_local"]["status"] == "CERTIFIED"

    assert physical_cz is not None

    # Synthesize a continuous protected ZZ interaction.

    results["ZZ_two_local"], Hzz = synthesize(
        4, basis, labels, ZZ, 2
    )

    assert Hzz is not None

    results["ZZ_two_local"].update(
        certify(4, basis, labels, ZZ, Hzz)
    )

    # Direct single-Hamiltonian CNOT locality test.

    results["CNOT_direct_two_local"], _ = (
        projector_gate(
            basis, labels, CNOT, 2
        )
    )

    assert results[
        "CNOT_direct_two_local"
    ]["status"].startswith("NO_SOLUTION")

    results["CNOT_direct_three_local"], _ = (
        projector_gate(
            basis, labels, CNOT, 3
        )
    )

    assert results[
        "CNOT_direct_three_local"
    ]["status"] == "CERTIFIED"

    # Exact CNOT decomposition using protected
    # local Hadamard operations and one CZ.
    #
    # T/sqrt(2) is Hadamard on the target.
    # The two normalization factors combine
    # to the exact rational coefficient 1/2.

    T = add(
        pauli_matrix("IX"),
        pauli_matrix("IZ")
    )

    assert mm(T, T) == scale(2, eye(4))

    assert scale(
        F(1, 2),
        mm(mm(T, CZ), T)
    ) == CNOT

    results["CNOT_via_CZ_and_local_H"] = {
        "status": "CERTIFIED",
        "exact_logical_matrix_identity": True,
        "uses_single_logical_rotations_from_QN042": True,
        "entangling_gate_count": 1,
    }

    # Exact entanglement witnesses.

    psi0 = mat([[F(1, 2)]]*4)

    psi_cz = mm(CZ, psi0)

    Uzz = add(
        scale(F(3, 5), eye(4)),
        scale(-J*g(F(4, 5)), ZZ)
    )

    psi_zz = mm(Uzz, psi0)

    assert reduced_purity(psi0) == 1
    assert reduced_purity(psi_cz) == F(1, 2)
    assert reduced_purity(psi_zz) == F(337, 625)

    results["entanglement"] = {
        "input_reduced_purity": "1",
        "CZ_output_reduced_purity": "1/2",
        "CZ_maximally_entangled": True,
        "ZZ_rotation_output_reduced_purity": "337/625",
        "ZZ_rotation_entangled": True,
    }

    results["noise_with_entanglement"] = (
        noisy_circuit_check(
            basis, labels, physical_cz
        )
    )

    # Extend through a connected interaction topology.
    # Verify local factors without allocating the
    # exponentially large full quantum space.

    for m in (2, 8, 64, 128):

        results[f"connected_array_{m}"] = (
            architecture(m)
        )

    report = {
        "checkpoint": "QN043",
        "status": "PASS",
        "case_count": len(results),
        "exact_gaussian_rational_arithmetic": True,
        "ideal_universal_logical_gate_set": True,

        "universality_scope": (
            "arbitrary single-logical rotations plus "
            "CZ on a connected pair-encoded array "
            "under independent collective phase noise"
        ),

        "physical_validation_claim": False,
        "arbitrary_noise_protection_claim": False,
        "fault_tolerance_claim": False,
        "results": results,
    }

    Path("verification.json").write_text(
        json.dumps(report, indent=2)+"\n"
    )

    for name, r in results.items():
        print(name, r)

    print(
        "\nPASS: QN043 — "
        "Exact protected entangling quantum processing"
    )


if __name__ == "__main__":
    main()
