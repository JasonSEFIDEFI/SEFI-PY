from dataclasses import dataclass
from fractions import Fraction as F
from pathlib import Path
import json


@dataclass(frozen=True)
class Q:
    re: F = F(0)
    im: F = F(0)

    def __post_init__(self):
        object.__setattr__(self, "re", F(self.re))
        object.__setattr__(self, "im", F(self.im))

    def __add__(self, other):
        b = q(other)
        return Q(self.re + b.re, self.im + b.im)

    __radd__ = __add__

    def __neg__(self):
        return Q(-self.re, -self.im)

    def __sub__(self, other):
        return self + (-q(other))

    def __mul__(self, other):
        b = q(other)
        return Q(
            self.re*b.re - self.im*b.im,
            self.re*b.im + self.im*b.re
        )

    __rmul__ = __mul__

    def __truediv__(self, n):
        return Q(self.re/F(n), self.im/F(n))

    def conj(self):
        return Q(self.re, -self.im)

    def abs2(self):
        return self.re**2 + self.im**2

    def as_json(self):
        return {
            "real": str(self.re),
            "imag": str(self.im)
        }


def q(x):
    return x if isinstance(x, Q) else Q(x)


def check(condition, message):
    if not condition:
        raise AssertionError(message)


def mat(rows):
    return tuple(tuple(q(x) for x in row) for row in rows)


def eye(n):
    return mat([
        [int(i == j) for j in range(n)]
        for i in range(n)
    ])


def diag(values):
    return mat([
        [values[i] if i == j else 0
         for j in range(len(values))]
        for i in range(len(values))
    ])


def zeros(m, n):
    return mat([[0]*n for _ in range(m)])


def dag(A):
    return tuple(
        tuple(x.conj() for x in col)
        for col in zip(*A)
    )


def mul(A, B):
    check(len(A[0]) == len(B), "Matrix dimension mismatch")
    return tuple(
        tuple(
            sum((a*b for a, b in zip(row, col)), Q())
            for col in zip(*B)
        )
        for row in A
    )


def add(A, B):
    return tuple(
        tuple(a+b for a, b in zip(ra, rb))
        for ra, rb in zip(A, B)
    )


def sub(A, B):
    return tuple(
        tuple(a-b for a, b in zip(ra, rb))
        for ra, rb in zip(A, B)
    )


def scale(s, A):
    return tuple(
        tuple(q(s)*a for a in row)
        for row in A
    )


def norm2(A):
    return sum(
        (x.abs2() for row in A for x in row),
        F(0)
    )


def trace(A):
    return sum(
        (A[i][i] for i in range(len(A))),
        Q()
    )


def code_columns(d, indices):
    return mat([
        [int(i == j) for j in indices]
        for i in range(d)
    ])


def operator_basis(V):
    d, k = len(V), len(V[0])

    for a in range(k):
        for b in range(k):
            yield tuple(
                tuple(
                    V[i][a]*V[j][b].conj()
                    for j in range(d)
                )
                for i in range(d)
            )


def scalar_action(A, V):
    k = len(V[0])

    check(
        mul(dag(V), V) == eye(k),
        "Encoding is not isometric"
    )

    AV = mul(A, V)
    B = mul(dag(V), AV)
    lam = trace(B)/k

    internal = sub(B, scale(lam, eye(k)))
    leakage = sub(AV, mul(V, B))
    full = sub(AV, scale(lam, V))

    internal2 = norm2(internal)
    leakage2 = norm2(leakage)
    full2 = norm2(full)

    check(
        mul(dag(V), leakage) == zeros(k, k),
        "Leakage not orthogonal"
    )

    check(
        full2 == internal2 + leakage2,
        "Residual identity failed"
    )

    return {
        "scalar": lam.as_json(),
        "projected_scalar": internal2 == 0,
        "no_leakage": leakage2 == 0,
        "passive_sovereignty": full2 == 0,
        "internal_residual_squared": str(internal2),
        "leakage_residual_squared": str(leakage2),
        "full_residual_squared": str(full2),
    }


def hamiltonian_certificate(N, V):
    check(N == dag(N), "Generator must be Hermitian")

    report = scalar_action(N, V)

    cross = all(
        mul(N, E) == mul(E, N)
        for E in operator_basis(V)
    )

    check(
        cross == report["passive_sovereignty"],
        "Hamiltonian crosscheck disagrees"
    )

    check(
        report["scalar"]["imag"] == "0",
        "Nonreal scalar"
    )

    report["operator_basis_crosscheck"] = cross
    report["status"] = (
        "PROTECTED" if cross else "NOT_PROTECTED"
    )

    return report


def apply_channel(Ks, E):
    out = zeros(len(E), len(E))

    for K in Ks:
        out = add(
            out,
            mul(mul(K, E), dag(K))
        )

    return out


def channel_certificate(Ks, V):
    d, k = len(V), len(V[0])

    check(
        mul(dag(V), V) == eye(k),
        "Encoding is not isometric"
    )

    check(bool(Ks), "Missing Kraus operators")

    check(
        all(
            len(K) == d and
            all(len(row) == d for row in K)
            for K in Ks
        ),
        "Kraus dimension mismatch"
    )

    completeness = zeros(d, d)

    for K in Ks:
        completeness = add(
            completeness,
            mul(dag(K), K)
        )

    if completeness != eye(d):
        return {
            "status": "INVALID_CHANNEL",
            "CPTP": False
        }

    reports = [
        scalar_action(K, V)
        for K in Ks
    ]

    passive = all(
        r["passive_sovereignty"]
        for r in reports
    )

    cross = all(
        apply_channel(Ks, E) == E
        for E in operator_basis(V)
    )

    check(
        passive == cross,
        "Channel crosscheck disagrees"
    )

    return {
        "status": (
            "PROTECTED" if passive
            else "NOT_PROTECTED"
        ),
        "CPTP": True,
        "all_kraus_scalar_on_code": passive,
        "operator_basis_crosscheck": cross,
        "kraus_certificates": reports,
    }


def main():
    I4 = eye(4)

    # Logical information is encoded in |01> and |10>.
    V = code_columns(4, [1, 2])

    collective = diag([2, 0, 0, -2])
    differential = diag([0, 2, -2, 0])
    Z1 = diag([1, 1, -1, -1])
    Z1Z2 = diag([1, -1, -1, 1])

    X1 = mat([
        [0, 0, 1, 0],
        [0, 0, 0, 1],
        [1, 0, 0, 0],
        [0, 1, 0, 0]
    ])

    i = Q(0, 1)

    Y1 = mat([
        [0, 0, -i, 0],
        [0, 0, 0, -i],
        [i, 0, 0, 0],
        [0, i, 0, 0]
    ])

    a = F(3, 5)
    b = F(4, 5)

    # Rational physical coordinate transformation.
    U = mat([
        [a, -b, 0, 0],
        [b, a, 0, 0],
        [0, 0, a, -b],
        [0, 0, b, a]
    ])

    check(
        mul(dag(U), U) == I4,
        "Invalid physical coordinate transformation"
    )

    Vr = mul(U, V)
    Nr = mul(mul(U, collective), dag(U))

    # Complex logical basis transformation.
    R = mat([
        [a, i*b],
        [i*b, a]
    ])

    check(
        mul(dag(R), R) == eye(2),
        "Invalid logical basis transformation"
    )

    Vcomplex = mul(V, R)

    tests = {}

    hamiltonian_cases = [
        ("collective_phase", collective, V, True),
        (
            "global_energy_shift",
            scale(F(7, 3), I4),
            V,
            True
        ),
        (
            "arbitrary_combination",
            add(
                scale(F(-11, 7), collective),
                scale(F(13, 5), I4)
            ),
            V,
            True
        ),
        ("noncoordinate_geometry", Nr, Vr, True),
        (
            "complex_logical_basis",
            collective,
            Vcomplex,
            True
        ),
        ("differential_phase", differential, V, False),
        ("projected_scalar_leakage", X1, V, False),
        ("complex_leakage", Y1, Vcomplex, False),
    ]

    for name, N, W, expected in hamiltonian_cases:
        tests[name] = hamiltonian_certificate(N, W)

        check(
            tests[name]["passive_sovereignty"] == expected,
            name
        )

    check(
        tests["projected_scalar_leakage"]["projected_scalar"],
        "Projection control"
    )

    check(
        not tests["projected_scalar_leakage"]["no_leakage"],
        "Leakage control"
    )

    check(
        tests["differential_phase"]["no_leakage"],
        "Differential control"
    )

    check(
        not tests["differential_phase"]["projected_scalar"],
        "Differential control"
    )

    # Multiple environmental outcomes can preserve information.
    common_channel = [
        scale(a, I4),
        scale(b, Z1Z2)
    ]

    amplitude_damping = [
        diag([1, 1, b, b]),
        mat([
            [0, 0, a, 0],
            [0, 0, 0, a],
            [0, 0, 0, 0],
            [0, 0, 0, 0]
        ])
    ]

    channels = {}

    channel_cases = [
        (
            "common_random_phase",
            common_channel,
            V,
            "PROTECTED"
        ),
        (
            "global_complex_phase",
            [scale(i, I4)],
            Vcomplex,
            "PROTECTED"
        ),
        (
            "rotated_common_noise",
            [
                mul(mul(U, K), dag(U))
                for K in common_channel
            ],
            Vr,
            "PROTECTED"
        ),
        (
            "logical_phase_control",
            [Z1],
            V,
            "NOT_PROTECTED"
        ),
        (
            "amplitude_damping_control",
            amplitude_damping,
            V,
            "NOT_PROTECTED"
        ),
        (
            "leaking_unitary_control",
            [X1],
            V,
            "NOT_PROTECTED"
        ),
        (
            "invalid_channel",
            [scale(a, I4)],
            V,
            "INVALID_CHANNEL"
        )
    ]

    for name, Ks, W, expected in channel_cases:
        channels[name] = channel_certificate(Ks, W)

        check(
            channels[name]["status"] == expected,
            name
        )

    # Verify invariance under a complex Kraus-basis change.
    K0, K1 = common_channel

    mix = [
        add(scale(a, K0), scale(i*b, K1)),
        add(scale(i*b, K0), scale(a, K1))
    ]

    check(
        all(
            apply_channel(mix, E)
            == apply_channel(common_channel, E)
            for E in operator_basis(I4)
        ),
        "Kraus remix changed channel"
    )

    channels["complex_kraus_remix"] = (
        channel_certificate(mix, V)
    )

    check(
        channels["complex_kraus_remix"]["status"]
        == "PROTECTED",
        "Kraus basis changed certificate"
    )

    report = {
        "checkpoint": "QN039",
        "status": "PASS",
        "exact_gaussian_rational_arithmetic": True,
        "physical_dimension": 4,
        "logical_dimension": 2,
        "logical_qubits": 1,
        "hamiltonian_cases": tests,
        "channel_cases": channels,
        "hamiltonian_case_count": len(tests),
        "channel_case_count": len(channels),
        "false_positive_projection_control_rejected": True,
        "physical_and_logical_basis_invariance_verified": True,
        "kraus_remix_invariance_verified": True,
        "universal_noise_immunity_claim": False,
        "dynamic_gate_closure_claim": False,
        "physical_validation_claim": False,
        "numerical_optimizer_required": False,
    }

    Path("verification.json").write_text(
        json.dumps(report, indent=2) + "\n"
    )

    for name, r in tests.items():
        print(
            name,
            r["status"],
            "residual_squared",
            r["full_residual_squared"]
        )

    for name, r in channels.items():
        print(name, r["status"])

    print(json.dumps(report, indent=2))
    print("\nPASS: QN039 — Exact geometric sovereignty")


if __name__ == "__main__":
    main()
