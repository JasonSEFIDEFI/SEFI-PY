import json
import time
import hashlib
from pathlib import Path

import numpy as np
import sympy as sp

start = time.perf_counter()
root = Path.home() / "Research/AQS-Research"
tol = 1e-10
rng = np.random.default_rng(20261211)

print("=" * 70)
print("AQS-005: GLOBAL SPECTRAL RECOVERY BOUND")
print("=" * 70)

# ==========================================================
# 0. Verify preceding checkpoint
# ==========================================================

previous = root / "results/AQS_004_certificate.json"

expected_hash = (
    "1b7030479bbc61709cf31f4cf0ce4571c68"
    "b730b095dbe807011ed60bab9bfaf"
)

actual_hash = hashlib.sha256(
    previous.read_bytes()
).hexdigest()

assert actual_hash == expected_hash

print("\nAQS-004 provenance: PASS")

# ==========================================================
# 1. Exact symbolic trace identity
# ==========================================================

d = 3

a = sp.symbols("a0:3", complex=True)
b = sp.symbols("b0:3", complex=True)

A = sp.diag(*a)
D = sp.diag(*b)

v = sp.Matrix([
    sp.conjugate(x) for x in a
])

w = sp.Matrix(b)

G = w * w.H

trace_term = sp.trace(A * D)

lhs = trace_term * sp.conjugate(trace_term)
rhs = (v.H * G * v)[0]

assert sp.expand(lhs-rhs) == 0

print("\n===== EXACT TRACE IDENTITY =====")
print("Kraus trace / Gram quadratic identity: PASS")

# ==========================================================
# 2. Exact circulant Fourier eigenvector identity
# ==========================================================

q, qc = sp.symbols("q qc", complex=True)

omega = (
    -sp.Rational(1, 2)
    + sp.I*sp.sqrt(3)/2
)

Gs = sp.Matrix([
    [1, q, qc],
    [qc, 1, q],
    [q, qc, 1]
])

for k in range(3):

    f = sp.Matrix([
        1, omega**k, omega**(2*k)
    ])

    lam = (
        1 + q*omega**k
        + qc*omega**(2*k)
    )

    residual = Gs*f-lam*f

    assert all(
        sp.simplify(x) == 0
        for x in residual
    )

    assert sp.simplify(
        (f.H*f)[0]-3
    ) == 0

print("Fourier eigenvector identities: PASS")
print("Equal-magnitude eigenvector norms: PASS")

# ==========================================================
# 3. Quantum channel utilities
# ==========================================================

def gram_kraus(G):
    vals, vecs = np.linalg.eigh(G)

    assert vals.min() >= -tol

    vals = np.maximum(vals, 0)

    return [
        np.diag(np.sqrt(lam)*vecs[:, j])
        for j, lam in enumerate(vals)
        if lam > 1e-15
    ]


def random_cptp(d, rank=4):
    M = (
        rng.normal(size=(rank*d, d))
        + 1j*rng.normal(size=(rank*d, d))
    )

    Q, _ = np.linalg.qr(M, mode="reduced")

    return [
        Q[j*d:(j+1)*d, :]
        for j in range(rank)
    ]


def random_gram(d, rank):
    X = (
        rng.normal(size=(d, rank))
        + 1j*rng.normal(size=(d, rank))
    )

    X /= np.linalg.norm(
        X, axis=1, keepdims=True
    )

    return X @ X.conj().T


def completeness(K):
    d = K[0].shape[0]

    return np.linalg.norm(
        sum(k.conj().T @ k for k in K)
        - np.eye(d)
    )


def fidelity(K):
    d = K[0].shape[0]

    return float(
        sum(abs(np.trace(k))**2 for k in K)
        / d**2
    )


def recovery_fidelity(A, K):
    d = K[0].shape[0]

    return float(
        sum(
            abs(np.trace(a @ k))**2
            for a in A
            for k in K
        ) / d**2
    )


def gram_recovery_fidelity(A, G):
    d = len(G)

    total = 0.0

    for a in A:
        v = np.diag(a).conj()
        total += np.vdot(v, G @ v).real

    return float(total/d**2)


def spectral_bound(G):
    return float(
        np.linalg.eigvalsh(G)[-1]/len(G)
    )


def bell_fidelity(A, K):
    d = K[0].shape[0]

    bell = np.eye(
        d, dtype=complex
    ).reshape(-1)/np.sqrt(d)

    result = 0.0

    for a in A:
        for k in K:

            out = np.kron(
                np.eye(d), a @ k
            ) @ bell

            result += abs(
                np.vdot(bell, out)
            )**2

    return float(result)

# ==========================================================
# 4. General spectral bound
# ==========================================================

dimensions = [2, 3, 4, 5, 8, 12, 16]

general_channels = 0
general_tests = 0

max_bound_violation = 0.0
max_trace_error = 0.0
max_bell_error = 0.0
max_completeness_error = 0.0

print("\n===== GENERAL CPTP SPECTRAL BOUND =====")

for d in dimensions:

    local_tests = 0

    for _ in range(64):

        rank = int(
            rng.integers(1, d+1)
        )

        G = random_gram(d, rank)
        K = gram_kraus(G)

        assert completeness(K) < tol

        bound = spectral_bound(G)

        general_channels += 1

        for j in range(32):

            A = random_cptp(d)

            err = completeness(A)

            max_completeness_error = max(
                max_completeness_error, err
            )

            assert err < tol

            f1 = recovery_fidelity(A, K)
            f2 = gram_recovery_fidelity(A, G)

            err = abs(f1-f2)

            max_trace_error = max(
                max_trace_error, err
            )

            assert err < tol

            # Independent reference-state calculation
            # on selected trials.

            if j == 0 and d <= 5:

                f3 = bell_fidelity(A, K)

                err = abs(f1-f3)

                max_bell_error = max(
                    max_bell_error, err
                )

                assert err < tol

            violation = f1-bound

            max_bound_violation = max(
                max_bound_violation,
                violation
            )

            assert violation < tol

            general_tests += 1
            local_tests += 1

    print(
        f"d={d:2d}: "
        f"{local_tests:5d} CPTP tests PASS"
    )

# ==========================================================
# 5. Exact saturation for circulant Gram channels
# ==========================================================

circulant_channels = 0
max_saturation_error = 0.0

print("\n===== CIRCULANT CHANNEL SATURATION =====")

for d in dimensions:

    F = np.exp(
        2j*np.pi
        * np.outer(np.arange(d), np.arange(d))
        / d
    ) / np.sqrt(d)

    assert np.allclose(
        F.conj().T @ F,
        np.eye(d),
        atol=tol,
        rtol=0
    )

    for _ in range(128):

        eigenvalues = d*rng.dirichlet(
            np.ones(d)
        )

        G = (
            F
            @ np.diag(eigenvalues)
            @ F.conj().T
        )

        assert np.allclose(
            np.diag(G), 1,
            atol=tol, rtol=0
        )

        k = int(np.argmax(eigenvalues))

        v = np.sqrt(d)*F[:, k]

        # Diagonal of the recovery operator is
        # the conjugate of the maximizing vector.

        U = np.diag(v.conj())

        assert completeness([U]) < tol

        K = gram_kraus(G)

        actual = recovery_fidelity([U], K)

        expected = eigenvalues[k]/d

        err = abs(actual-expected)

        max_saturation_error = max(
            max_saturation_error, err
        )

        assert err < tol

        assert abs(
            expected-spectral_bound(G)
        ) < tol

        circulant_channels += 1

    print(
        f"d={d:2d}: "
        "128 saturation certificates PASS"
    )

# ==========================================================
# 6. Symmetric qutrit theorem
# ==========================================================

qutrit_channels = 0
rejected = 0
qutrit_recovery_tests = 0
max_qutrit_error = 0.0

records = []

print("\n===== SYMMETRIC QUTRIT THEOREM =====")

for r in np.linspace(0, 1, 51):

    for phi in np.linspace(
        -np.pi, np.pi, 101
    ):

        q = r*np.exp(1j*phi/3)

        G = np.array([
            [1, q, q.conjugate()],
            [q.conjugate(), 1, q],
            [q, q.conjugate(), 1]
        ], dtype=complex)

        vals = np.linalg.eigvalsh(G)

        if vals.min() < -tol:
            rejected += 1
            continue

        K = gram_kraus(G)

        formula = (
            1+2*r*np.cos(phi/3)
        )/3

        spectral = spectral_bound(G)

        observed = fidelity(K)

        err = max(
            abs(formula-spectral),
            abs(formula-observed)
        )

        max_qutrit_error = max(
            max_qutrit_error, err
        )

        assert err < tol

        # Challenge with unrestricted logical
        # CPTP recovery operations.

        for _ in range(8):

            A = random_cptp(3)

            actual = recovery_fidelity(A, K)

            assert actual <= formula+tol

            qutrit_recovery_tests += 1

        unfrustrated = (1+2*r)/3

        records.append({
            "r": float(r),
            "phi": float(phi),
            "optimal_fidelity": float(formula),
            "spectral_bound": spectral,
            "unfrustrated_bound": float(unfrustrated),
            "frustration_penalty": float(
                unfrustrated-formula
            )
        })

        qutrit_channels += 1

print("Physical qutrit channels:", qutrit_channels)
print("Rejected configurations:", rejected)
print("Qutrit CPTP tests:", qutrit_recovery_tests)

# ==========================================================
# 7. Non-saturation control
# ==========================================================

# A general Gram matrix need not have a flat
# principal eigenvector.

G = np.array([
    [1, 0.8, 0],
    [0.8, 1, 0],
    [0, 0, 1]
], dtype=complex)

K = gram_kraus(G)

spectral = spectral_bound(G)
attained = fidelity(K)

assert abs(spectral-0.6) < tol
assert abs(attained-4.6/9) < tol
assert attained < spectral-tol

print("\n===== NON-SATURATION CONTROL =====")
print("General spectral upper bound:", spectral)
print("Attainable magnitude bound:", attained)
print("Universal saturation claim rejected: PASS")

# ==========================================================
# 8. Save certificate
# ==========================================================

result = {
    "checkpoint": "AQS-005",
    "previous_certificate_sha256": actual_hash,
    "symbolic_trace_identity": True,
    "symbolic_fourier_identity": True,
    "general_spectral_bound": "lambda_max(Gamma)/d",
    "dimensions": dimensions,
    "general_channels": general_channels,
    "general_cptp_tests": general_tests,
    "circulant_saturation_channels": circulant_channels,
    "qutrit_channels": qutrit_channels,
    "qutrit_rejected": rejected,
    "qutrit_cptp_tests": qutrit_recovery_tests,
    "max_bound_violation": max_bound_violation,
    "max_trace_error": max_trace_error,
    "max_bell_error": max_bell_error,
    "max_completeness_error": max_completeness_error,
    "max_saturation_error": max_saturation_error,
    "max_qutrit_error": max_qutrit_error,
    "qutrit_formula": "(1+2*r*cos(phi/3))/3",
    "scope": "logical-only CPTP recovery",
    "general_bound_always_attainable": False,
    "novelty_established": False,
    "hardware_validation": False,
    "records": records,
    "runtime_seconds": time.perf_counter()-start
}

output = root / "results/AQS_005_certificate.json"

output.write_text(
    json.dumps(result, indent=2)
)

print("\n===== VERIFICATION SUMMARY =====")

for key in [
    "general_channels",
    "general_cptp_tests",
    "circulant_saturation_channels",
    "qutrit_channels",
    "qutrit_cptp_tests",
    "max_bound_violation",
    "max_trace_error",
    "max_bell_error",
    "max_completeness_error",
    "max_saturation_error",
    "max_qutrit_error",
    "runtime_seconds"
]:
    print(key, ":", result[key])

print("\nCertificate:", output)
print("AQS-005: PASS")
print("NOVELTY ESTABLISHED: FALSE")
