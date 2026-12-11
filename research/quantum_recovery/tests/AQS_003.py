import json
import time
from pathlib import Path

import numpy as np
import sympy as sp

start = time.perf_counter()
root = Path.home() / "Research/AQS-Research"
tol = 1e-11

print("=" * 65)
print("AQS-003: RESIDUAL COHERENCE AND OPTIMAL PHASE RECOVERY")
print("=" * 65)

# ==========================================================
# 1. Exact symbolic identities
# ==========================================================

r = sp.symbols("r", nonnegative=True, real=True)
theta = sp.symbols("theta", real=True)

z = r * (sp.cos(theta) + sp.I * sp.sin(theta))

Gamma = sp.Matrix([
    [1, z],
    [sp.conjugate(z), 1]
])

Fe = sp.simplify(sum(Gamma) / 4)

assert sp.simplify(
    Fe - (1 + r * sp.cos(theta)) / 2
) == 0

U = sp.diag(1, sp.cos(theta) + sp.I * sp.sin(theta))

corrected = (U * Gamma * U.H).applyfunc(lambda x: sp.trigsimp(sp.expand_complex(x)))

assert sp.simplify(corrected[0, 1] - r) == 0
assert sp.simplify(corrected[1, 0] - r) == 0

Fe_opt = sp.simplify(sum(corrected) / 4)

assert sp.simplify(Fe_opt - (1 + r) / 2) == 0

print("\n===== EXACT SYMBOLIC RESULTS =====")
print("Original fidelity:", Fe)
print("Corrected fidelity:", Fe_opt)
print("Symbolic identities: PASS")

# ==========================================================
# 2. Physical quantum channel
# ==========================================================

I = np.eye(2, dtype=complex)
Z = np.diag([1, -1]).astype(complex)

bell = np.array([1, 0, 0, 1], dtype=complex)
bell /= np.sqrt(2)

rho_bell = np.outer(bell, bell.conj())

def kraus_channel(z):
    magnitude = abs(z)
    phase = np.angle(z)

    if magnitude > 1 + tol:
        raise ValueError("Invalid coherence magnitude")

    magnitude = min(magnitude, 1.0)

    p = (1 + magnitude) / 2

    phase_gate = np.diag([
        1,
        np.exp(-1j * phase)
    ])

    return [
        np.sqrt(p) * phase_gate,
        np.sqrt(1 - p) * phase_gate @ Z
    ]

def apply_channel(rho, kraus):
    return sum(
        k @ rho @ k.conj().T
        for k in kraus
    )

def entanglement_fidelity(kraus):
    return sum(
        abs(np.trace(k)) ** 2
        for k in kraus
    ) / 4

def bell_fidelity(kraus):
    out = sum(
        np.kron(I, k)
        @ rho_bell
        @ np.kron(I, k).conj().T
        for k in kraus
    )

    assert abs(np.trace(out) - 1) < tol
    assert np.min(np.linalg.eigvalsh(out)) > -tol

    return float(np.real(
        bell.conj() @ out @ bell
    ))

def random_cptp(rng, rank=4):
    A = (
        rng.normal(size=(2 * rank, 2))
        + 1j * rng.normal(size=(2 * rank, 2))
    )

    Q, _ = np.linalg.qr(A, mode="reduced")

    return [
        Q[2*j:2*j+2, :]
        for j in range(rank)
    ]

def completeness(kraus):
    return np.linalg.norm(
        sum(k.conj().T @ k for k in kraus) - I
    )

def compose(recovery, noise):
    return [
        a @ b
        for a in recovery
        for b in noise
    ]

# ==========================================================
# 3. Exact upper-bound argument for arbitrary CPTP recovery
# ==========================================================

# After phase compensation:
#
# Lambda(rho) = p*rho + (1-p)*Z*rho*Z
# p = (1+r)/2 >= 1/2.
#
# For recovery Kraus A_j:
#
# Fe = (1/4) sum_j [
#     p |Tr(A_j)|^2
#     + (1-p)|Tr(A_j Z)|^2
# ]
#
# Since p >= 1-p:
#
# Fe <= (p/4) sum_j [
#     |Tr(A_j)|^2 + |Tr(A_j Z)|^2
# ]
#
# Pauli orthogonality and trace preservation imply
# the sum in brackets is <= 4.
#
# Hence Fe <= p, attained by identity recovery.

a, b, c, d = sp.symbols("a b c d", complex=True)

A = sp.Matrix([[a, b], [c, d]])
Zs = sp.diag(1, -1)

def abs2(x):
    return x * sp.conjugate(x)

lhs = abs2(sp.trace(A)) + abs2(sp.trace(A * Zs))

rhs = 2 * (
    abs2(a) + abs2(d)
)

assert sp.expand(lhs - rhs) == 0

print("\n===== CPTP RECOVERY BOUND =====")
print("Diagonal trace identity: PASS")
print("Upper bound: (1 + |z|)/2")
print("Scope: recovery acting on logical qubit alone")

# ==========================================================
# 4. Independent numerical verification
# ==========================================================

rng = np.random.default_rng(20261211)

records = []
max_formula_error = 0.0
max_bell_error = 0.0
max_bound_violation = 0.0
max_completeness_error = 0.0

for magnitude in np.linspace(0, 1, 21):
    for phase in np.linspace(-np.pi, np.pi, 33):

        z = magnitude * np.exp(1j * phase)
        K = kraus_channel(z)

        error = completeness(K)
        max_completeness_error = max(
            max_completeness_error, error
        )
        assert error < tol

        # Check off-diagonal channel orientation.
        E01 = np.array([[0, 1], [0, 0]], dtype=complex)

        assert np.allclose(
            apply_channel(E01, K),
            z * E01,
            atol=tol,
            rtol=0
        )

        expected = (1 + z.real) / 2
        observed = entanglement_fidelity(K)

        max_formula_error = max(
            max_formula_error,
            abs(expected - observed)
        )

        assert abs(expected - observed) < tol

        independent = bell_fidelity(K)

        max_bell_error = max(
            max_bell_error,
            abs(independent - observed)
        )

        assert abs(independent - observed) < tol

        correction = np.diag([
            1,
            np.exp(1j * np.angle(z))
        ])

        corrected_K = [
            correction @ k for k in K
        ]

        optimum = (1 + abs(z)) / 2
        corrected_fidelity = entanglement_fidelity(
            corrected_K
        )

        assert abs(
            corrected_fidelity - optimum
        ) < tol

        # Challenge the bound using arbitrary CPTP maps.
        for _ in range(32):
            recovery = random_cptp(rng)

            assert completeness(recovery) < tol

            candidate = entanglement_fidelity(
                compose(recovery, K)
            )

            violation = candidate - optimum

            max_bound_violation = max(
                max_bound_violation,
                violation
            )

            assert violation < tol

        records.append({
            "magnitude": float(magnitude),
            "phase": float(phase),
            "original_fidelity": float(observed),
            "optimal_fidelity": float(optimum)
        })

# ==========================================================
# 5. Exact limiting cases
# ==========================================================

for z, expected, optimum in [
    (1, 1, 1),
    (-1, 0, 1),
    (1j, 0.5, 1),
    (0, 0.5, 0.5),
    (0.5, 0.75, 0.75)
]:
    K = kraus_channel(z)

    assert abs(
        entanglement_fidelity(K) - expected
    ) < tol

    U = np.diag([
        1,
        np.exp(1j * np.angle(z))
    ])

    assert abs(
        entanglement_fidelity([U @ k for k in K])
        - optimum
    ) < tol

print("\n===== NUMERICAL VERIFICATION =====")
print("Channel configurations:", len(records))
print("Random CPTP recovery tests:", len(records) * 32)
print("Maximum formula error:", max_formula_error)
print("Maximum Bell fidelity error:", max_bell_error)
print("Maximum completeness error:", max_completeness_error)
print("Maximum bound violation:", max_bound_violation)
print("Limiting cases: PASS")

result = {
    "checkpoint": "AQS-003",
    "symbolic_identities_verified": True,
    "channel_configurations": len(records),
    "random_cptp_tests": len(records) * 32,
    "max_formula_error": max_formula_error,
    "max_bell_error": max_bell_error,
    "max_completeness_error": max_completeness_error,
    "max_bound_violation": max_bound_violation,
    "optimal_fidelity": "(1 + abs(z))/2",
    "recovery_scope": "decoded logical qubit alone",
    "novelty_established": False,
    "physical_hardware_validated": False,
    "records": records,
    "runtime_seconds": time.perf_counter() - start
}

output = root / "results/AQS_003_certificate.json"

output.write_text(json.dumps(result, indent=2))

print("\nCertificate:", output)
print("Runtime:", result["runtime_seconds"], "seconds")
print("\nAQS-003: PASS")
print("NOVELTY ESTABLISHED: FALSE")
