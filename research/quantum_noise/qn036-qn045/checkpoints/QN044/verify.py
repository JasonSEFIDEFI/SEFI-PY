from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import json
import sys
import numpy as np
from scipy.linalg import expm

sys.path.insert(
    0,
    str(Path(__file__).resolve().parents[1] / "QN042")
)

from verify import (
    G, g, Z, ONE, J, mat, eye, dag, mm, add, scale,
    code_matrix, pauli_matrix,
)

FIDELITY_TARGET = F(999, 1000)
LEAKAGE_TARGET = F(1, 1000)


def sub(A, B):
    return add(A, scale(-1, B))


def trace(A):
    return sum(
        (A[i][i] for i in range(len(A))),
        Z
    )


def mp(A):
    return np.array([
        [
            complex(float(x.re), float(x.im))
            for x in row
        ]
        for row in A
    ], dtype=complex)


def diagonal(values):
    return mat([
        [
            a if i == j else 0
            for j in range(len(values))
        ]
        for i, a in enumerate(values)
    ])


def gram(A):
    return mm(dag(A), A)


def gershgorin_upper(M):
    """
    Exact upper bound for the largest
    eigenvalue of a Hermitian PSD matrix.
    """

    assert M == dag(M)

    return max(
        M[i][i].re + sum(
            abs(x.re)+abs(x.im)
            for j, x in enumerate(M[i])
            if i != j
        )
        for i in range(len(M))
    )


def ceil_sqrt(x, denominator=10**6):
    """
    Certified rational square-root upper bound.
    No floating-point arithmetic is used.
    """

    assert x >= 0

    n = isqrt(
        (x.numerator*denominator**2)
        // x.denominator
    )

    if F(n*n, denominator**2) < x:
        n += 1

    bound = F(n, denominator)

    assert bound**2 >= x

    return bound


def residual(A, V):

    k = len(V[0])

    AV = mm(A, V)
    C = mm(dag(V), AV)

    c = trace(C)*F(1, k)

    internal = sub(
        C,
        scale(c, eye(k))
    )

    leakage = sub(
        AV,
        mm(V, C)
    )

    harmful = sub(
        AV,
        scale(c, V)
    )

    assert mm(dag(V), leakage) == scale(0, eye(k))

    assert gram(harmful) == add(
        gram(internal),
        gram(leakage)
    )

    return c, internal, leakage, harmful


def result_status(fidelity_lower, leakage_upper):

    return (
        "CERTIFIED"
        if fidelity_lower >= FIDELITY_TARGET
        and leakage_upper <= LEAKAGE_TARGET
        else "FALLBACK_REQUIRED"
    )


def hamiltonian_case(H0, V, terms, schedule):
    """
    terms:
        name, Hermitian disturbance, coefficient bound

    schedule:
        duration, coefficient list

    Units: hbar = 1.
    """

    d = len(V)
    k = len(V[0])

    assert H0 == dag(H0)
    assert mm(dag(V), V) == eye(k)

    P = mm(V, dag(V))

    assert mm(P, mm(H0, V)) == mm(H0, V)

    details = {}
    scalars = []

    speed = F(0)
    leak_speed = F(0)

    for name, E, radius in terms:

        assert E == dag(E)
        assert radius >= 0

        c, B, L, R = residual(E, V)

        assert c.im == 0

        s2 = gershgorin_upper(gram(R))
        ell2 = gershgorin_upper(gram(L))

        internal2 = gershgorin_upper(gram(B))

        s = ceil_sqrt(s2)
        ell = ceil_sqrt(ell2)

        speed += radius*s
        leak_speed += radius*ell

        scalars.append(c.re)

        details[name] = {
            "coefficient_radius": str(radius),
            "harmless_scalar": str(c.re),
            "harmful_norm_upper": str(s),
            "leakage_norm_upper": str(ell),

            "internal_norm_upper": str(
                ceil_sqrt(internal2)
            ),
        }

    for t, values in schedule:

        assert t >= 0
        assert len(values) == len(terms)

        assert all(
            abs(v) <= r
            for v, (_, _, r) in zip(values, terms)
        )

    T = sum(
        (t for t, _ in schedule),
        F(0)
    )

    delta = T*speed
    delta_l = T*leak_speed

    fidelity = max(F(0), 1-delta**2)

    leakage = min(F(1), delta_l**2)

    # Independent numerical propagation.
    #
    # The exact certificate covers every
    # coefficient history within the specified
    # uncertainty box, not only this schedule.

    Vn = mp(V)
    Hn = mp(H0)
    Pn = mp(P)

    Un = np.eye(d, dtype=complex)
    Uref = np.eye(d, dtype=complex)

    for t, values in schedule:

        H = Hn.copy()
        shift = F(0)

        for v, (_, E, _), c in zip(
            values, terms, scalars
        ):

            H += float(v)*mp(E)
            shift += v*c

        Un = expm(
            -1j*float(t)*H
        ) @ Un

        Uref = expm(
            -1j*float(t)*(
                Hn+float(shift)*np.eye(d)
            )
        ) @ Uref

    error = np.linalg.norm(
        (Un-Uref) @ Vn,
        2
    )

    leak = np.linalg.norm(
        (np.eye(d)-Pn) @ Un @ Vn,
        2
    )

    assert error <= float(delta)+1e-9
    assert leak <= float(delta_l)+1e-9

    return {
        "status": result_status(fidelity, leakage),

        "duration": str(T),

        "harmful_amplitude_upper": str(delta),

        "leakage_amplitude_upper": str(delta_l),

        "worst_case_pure_state_fidelity_lower":
            str(fidelity),

        "fidelity_lower_numeric":
            float(fidelity),

        "worst_case_leakage_probability_upper":
            str(leakage),

        "leakage_probability_upper_numeric":
            float(leakage),

        "half_diamond_distance_upper":
            str(min(F(1), delta)),

        "valid_with_reference_system": True,

        "numerical_propagation_crosscheck": True,

        "terms": details,
    }


def channel_case(Ks, V):
    """
    Exact protection bounds for a CPTP channel,
    including nonunitary leakage.
    """

    d = len(V)
    k = len(V[0])

    assert mm(dag(V), V) == eye(k)

    completeness = scale(0, eye(d))
    harmful_gram = scale(0, eye(k))
    leakage_gram = scale(0, eye(k))

    for K in Ks:

        completeness = add(
            completeness,
            gram(K)
        )

        _, _, L, R = residual(K, V)

        harmful_gram = add(
            harmful_gram,
            gram(R)
        )

        leakage_gram = add(
            leakage_gram,
            gram(L)
        )

    if completeness != eye(d):

        return {
            "status": "INVALID_CHANNEL",
            "CPTP": False
        }

    risk = gershgorin_upper(harmful_gram)

    leak_risk = gershgorin_upper(leakage_gram)

    fidelity = max(F(0), 1-risk)

    leakage = min(F(1), leak_risk)

    # Independent numerical crosschecks using
    # system-reference entangled states.
    #
    # The exact Gram bound applies to all states.

    rng = np.random.default_rng(44)

    W = np.kron(mp(V), np.eye(k))
    P = W @ W.conj().T

    Kref = [
        np.kron(mp(K), np.eye(k))
        for K in Ks
    ]

    for _ in range(24):

        psi = (
            rng.normal(size=k*k)
            + 1j*rng.normal(size=k*k)
        )

        psi /= np.linalg.norm(psi)

        phi = W @ psi

        outs = [
            M @ phi
            for M in Kref
        ]

        f = sum(
            abs(np.vdot(phi, v))**2
            for v in outs
        )

        l = sum(
            np.linalg.norm(v-P@v)**2
            for v in outs
        )

        assert f >= float(fidelity)-1e-10
        assert l <= float(leakage)+1e-10

    return {
        "status": result_status(fidelity, leakage),

        "CPTP": True,

        "worst_case_pure_state_fidelity_lower":
            str(fidelity),

        "fidelity_lower_numeric":
            float(fidelity),

        "worst_case_leakage_probability_upper":
            str(leakage),

        "leakage_probability_upper_numeric":
            float(leakage),

        "half_diamond_distance_upper":
            str(min(F(1), ceil_sqrt(risk))),

        "valid_with_reference_system": True,

        "numerical_reference_state_checks": 24,
    }


def kron(A, B):

    return tuple(
        tuple(
            A[i][j]*B[a][b]
            for j in range(len(A[0]))
            for b in range(len(B[0]))
        )
        for i in range(len(A))
        for a in range(len(B))
    )


def main():

    V = code_matrix(2, [1, 2])

    I4 = eye(4)

    common = scale(
        F(1, 2),
        add(
            pauli_matrix("ZI"),
            pauli_matrix("IZ")
        )
    )

    diff = scale(
        F(1, 2),
        sub(
            pauli_matrix("ZI"),
            pauli_matrix("IZ")
        )
    )

    flip = pauli_matrix("XI")

    exchange = scale(
        F(1, 2),
        add(
            pauli_matrix("XX"),
            pauli_matrix("YY")
        )
    )

    eps = F(1, 100)

    results = {}

    # Large common noise must remain harmless.

    results["large_common_noise"] = hamiltonian_case(
        exchange,
        V,
        [
            ("common", common, F(1000))
        ],
        [
            (F(1), [F(1000)])
        ]
    )

    assert results[
        "large_common_noise"
    ]["fidelity_lower_numeric"] == 1

    # Differential phase disturbance.

    results["differential_phase"] = hamiltonian_case(
        exchange,
        V,
        [
            ("differential", diff, eps)
        ],
        [
            (F(1), [eps])
        ]
    )

    assert results[
        "differential_phase"
    ]["worst_case_leakage_probability_upper"] == "0"

    # Leakage-producing disturbance.

    results["weak_leakage"] = hamiltonian_case(
        exchange,
        V,
        [
            ("bit_flip", flip, eps)
        ],
        [
            (F(1), [eps])
        ]
    )

    assert results[
        "weak_leakage"
    ]["worst_case_leakage_probability_upper"] == "1/10000"

    # Time-dependent mixtures of harmless
    # and harmful geometric disturbances.

    results["mixed_time_dependent_noise"] = (
        hamiltonian_case(
            exchange,
            V,
            [
                ("common", common, F(1000)),
                ("global", I4, F(100)),
                ("differential", diff, eps),
                ("leakage", flip, eps),
                ("control_calibration", exchange, eps)
            ],
            [
                (
                    F(1, 2),
                    [F(500), F(100), eps, -eps, eps]
                ),
                (
                    F(1, 2),
                    [F(-1000), F(-50), -eps, eps, -eps]
                )
            ]
        )
    )

    assert results[
        "mixed_time_dependent_noise"
    ]["harmful_amplitude_upper"] == "3/100"

    # Reject protection when uncertainty is excessive.

    results["excessive_uncertainty"] = (
        hamiltonian_case(
            exchange,
            V,
            [
                ("leakage", flip, F(1, 5))
            ],
            [
                (F(1), [F(1, 5)])
            ]
        )
    )

    assert results[
        "excessive_uncertainty"
    ]["status"] == "FALLBACK_REQUIRED"

    # Protected entangling Hamiltonian on two pairs.

    V4 = code_matrix(
        4,
        [
            low | (high << 2)
            for high in (1, 2)
            for low in (1, 2)
        ]
    )

    Hcz = scale(
        F(1, 4),
        add(
            sub(
                sub(
                    eye(16),
                    pauli_matrix("IZII")
                ),
                pauli_matrix("IIIZ")
            ),
            pauli_matrix("IZIZ")
        )
    )

    results["entangling_gate_with_drift"] = (
        hamiltonian_case(
            Hcz,
            V4,
            [
                (
                    "differential",
                    pauli_matrix("ZIII"),
                    F(1, 1000)
                ),
                (
                    "leakage",
                    pauli_matrix("IIXI"),
                    F(1, 1000)
                )
            ],
            [
                (
                    F(22, 7),
                    [F(1, 1000), F(-1, 1000)]
                )
            ]
        )
    )

    # Exact CPTP common-phase channel.

    a = F(3, 5)
    b = F(4, 5)

    results["common_random_phase_channel"] = channel_case(
        [
            scale(a, I4),
            scale(b, pauli_matrix("ZZ"))
        ],
        V
    )

    assert results[
        "common_random_phase_channel"
    ]["fidelity_lower_numeric"] == 1

    # Rational weak-noise amplitudes.

    t = F(1, 100)

    a = (1-t*t)/(1+t*t)
    b = 2*t/(1+t*t)

    assert a*a+b*b == 1

    results["weak_differential_phase_channel"] = (
        channel_case(
            [
                scale(a, I4),
                scale(b, pauli_matrix("ZI"))
            ],
            V
        )
    )

    # Nonunitary amplitude damping on low physical bit.

    K0 = kron(
        eye(2),
        diagonal([1, a])
    )

    K1 = kron(
        eye(2),
        mat([
            [0, b],
            [0, 0]
        ])
    )

    results["weak_amplitude_damping_channel"] = (
        channel_case([K0, K1], V)
    )

    results["strong_amplitude_damping_channel"] = (
        channel_case(
            [
                kron(
                    eye(2),
                    diagonal([1, F(4, 5)])
                ),
                kron(
                    eye(2),
                    mat([
                        [0, F(3, 5)],
                        [0, 0]
                    ])
                )
            ],
            V
        )
    )

    results["invalid_channel_control"] = channel_case(
        [
            scale(F(1, 2), I4)
        ],
        V
    )

    assert results[
        "invalid_channel_control"
    ]["status"] == "INVALID_CHANNEL"

    expected_fallback = {
        "excessive_uncertainty",
        "strong_amplitude_damping_channel"
    }

    for name, r in results.items():

        expected = (
            "INVALID_CHANNEL"
            if name == "invalid_channel_control"
            else "FALLBACK_REQUIRED"
            if name in expected_fallback
            else "CERTIFIED"
        )

        assert r["status"] == expected, name

    report = {
        "checkpoint": "QN044",
        "status": "PASS",
        "case_count": len(results),
        "exact_rational_certificate_arithmetic": True,

        "fidelity_target":
            str(FIDELITY_TARGET),

        "leakage_target":
            str(LEAKAGE_TARGET),

        "bounds_cover_reference_entanglement": True,
        "hamiltonian_time_units": "hbar=1",
        "physical_validation_claim": False,
        "fault_tolerance_claim": False,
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
                "harmful_amplitude_upper",
                "fidelity_lower_numeric",
                "leakage_probability_upper_numeric",
                "half_diamond_distance_upper",
            )
            if key in r
        })

    print(
        "\nPASS: QN044 — "
        "Robust geometric sovereignty and leakage bounds"
    )


if __name__ == "__main__":
    main()
