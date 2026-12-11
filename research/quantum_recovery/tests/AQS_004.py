import json
import time
from pathlib import Path

import numpy as np
import sympy as sp
from scipy.optimize import minimize

start = time.perf_counter()
root = Path.home() / "Research/AQS-Research"
tol = 1e-10

print("=" * 65)
print("AQS-004: GEOMETRIC PHASE FRUSTRATION")
print("=" * 65)

# ==========================================================
# 1. Exact symbolic identities
# ==========================================================

a, b, c = sp.symbols("a b c", complex=True)
x, y, z = sp.symbols("x y z", real=True)

Gamma = sp.Matrix([
    [1, a, sp.conjugate(c)],
    [sp.conjugate(a), 1, b],
    [c, sp.conjugate(b), 1]
])

ap = a * sp.exp(sp.I * (x-y))
bp = b * sp.exp(sp.I * (y-z))
cp = c * sp.exp(sp.I * (z-x))

assert sp.simplify(ap * bp * cp - a*b*c) == 0

det_expected = (
    1
    - a*sp.conjugate(a)
    - b*sp.conjugate(b)
    - c*sp.conjugate(c)
    + a*b*c
    + sp.conjugate(a*b*c)
)

assert sp.expand(Gamma.det() - det_expected) == 0

r, phi = sp.symbols("r phi", real=True)

det_symmetric = (
    1 - 3*r**2 + 2*r**3*sp.cos(phi)
)

print("\n===== EXACT SYMBOLIC RESULTS =====")
print("Closed-cycle product invariant: PASS")
print("Gram determinant identity: PASS")
print("Symmetric determinant:", det_symmetric)

# ==========================================================
# 2. Physical residual Gram channels
# ==========================================================

def gram(r, phi):
    q = r * np.exp(1j * phi / 3)

    return np.array([
        [1, q, q.conjugate()],
        [q.conjugate(), 1, q],
        [q, q.conjugate(), 1]
    ], dtype=complex)

def kraus_from_gram(G):
    vals, vecs = np.linalg.eigh(G)

    if vals.min() < -tol:
        raise ValueError("Nonphysical Gram matrix")

    vals = np.maximum(vals, 0)

    return [
        np.diag(np.sqrt(v) * vecs[:, j])
        for j, v in enumerate(vals)
    ]

def fidelity(K):
    return float(
        sum(abs(np.trace(k))**2 for k in K) / 9
    )

def phase_fidelity(G, angles):
    u = np.exp(1j * np.array([
        0, angles[0], angles[1]
    ]))

    corrected = (
        u[:, None] * G * u.conj()[None, :]
    )

    return float(corrected.sum().real / 9)

def optimum_formula(r, phi):
    return (1 + 2*r*np.cos(phi/3)) / 3

def upper_bound(r):
    return (1 + 2*r) / 3

# Independent reference-entanglement calculation.

bell = np.eye(3, dtype=complex).reshape(-1)
bell /= np.sqrt(3)

rho_bell = np.outer(bell, bell.conj())

def bell_fidelity(K):
    output = np.zeros((9, 9), dtype=complex)

    for k in K:
        M = np.kron(np.eye(3), k)
        output += M @ rho_bell @ M.conj().T

    assert abs(np.trace(output)-1) < tol
    assert np.linalg.eigvalsh(output).min() > -tol

    return float(
        np.real(bell.conj() @ output @ bell)
    )

# ==========================================================
# 3. Physical admissibility and optimization
# ==========================================================

rng = np.random.default_rng(20261211)

records = []
rejected = 0
max_det_error = 0.0
max_kraus_error = 0.0
max_bell_error = 0.0
max_optimization_error = 0.0
max_upper_violation = 0.0

for radius in np.linspace(0, 1, 21):
    for phase in np.linspace(-np.pi, np.pi, 25):

        G = gram(radius, phase)

        det_numeric = np.linalg.det(G).real

        det_exact = (
            1 - 3*radius**2
            + 2*radius**3*np.cos(phase)
        )

        err = abs(det_numeric-det_exact)
        max_det_error = max(max_det_error, err)
        assert err < tol

        if np.linalg.eigvalsh(G).min() < -tol:
            rejected += 1
            continue

        K = kraus_from_gram(G)

        complete = sum(
            k.conj().T @ k for k in K
        )

        err = np.linalg.norm(
            complete - np.eye(3)
        )

        max_kraus_error = max(
            max_kraus_error, err
        )

        assert err < tol

        # Verify every logical matrix unit.

        for i in range(3):
            for j in range(3):

                M = np.zeros((3, 3), complex)
                M[i, j] = 1

                output = sum(
                    k @ M @ k.conj().T
                    for k in K
                )

                assert np.allclose(
                    output, G[i, j]*M,
                    atol=tol, rtol=0
                )

        analytic = optimum_formula(radius, phase)
        observed = fidelity(K)
        independent = bell_fidelity(K)

        assert abs(observed-analytic) < tol

        err = abs(independent-observed)
        max_bell_error = max(max_bell_error, err)
        assert err < tol

        # Apply an arbitrary gauge transformation.
        # The optimizer does not receive its inverse.

        gauge = rng.uniform(-np.pi, np.pi, 3)
        u = np.exp(1j*gauge)

        Gg = u[:, None]*G*u.conj()[None, :]

        original_cycle = G[0,1]*G[1,2]*G[2,0]
        new_cycle = Gg[0,1]*Gg[1,2]*Gg[2,0]

        assert abs(
            original_cycle-new_cycle
        ) < tol

        # Independent multistart numerical optimization.

        candidates = []

        for _ in range(8):
            initial = rng.uniform(-np.pi, np.pi, 2)

            opt = minimize(
                lambda t: -phase_fidelity(Gg, t),
                initial,
                method="BFGS",
                options={
                    "gtol": 1e-9,
                    "maxiter": 200
                }
            )

            candidates.append(-float(opt.fun))

        numerical = max(candidates)

        err = abs(numerical-analytic)

        max_optimization_error = max(
            max_optimization_error, err
        )

        assert err < 1e-7

        bound = upper_bound(radius)

        max_upper_violation = max(
            max_upper_violation,
            numerical-bound
        )

        assert numerical <= bound + tol

        records.append({
            "r": float(radius),
            "cycle_phase": float(phase),
            "determinant": float(det_numeric),
            "analytic_fidelity": float(analytic),
            "numerical_fidelity": float(numerical),
            "unfrustrated_bound": float(bound),
            "frustration_penalty": float(
                bound-analytic
            )
        })

# ==========================================================
# 4. Exact limiting cases
# ==========================================================

assert abs(optimum_formula(0, 0)-1/3) < tol
assert abs(optimum_formula(1, 0)-1) < tol
assert abs(optimum_formula(0.5, np.pi)-0.5) < tol

# Nonphysical negative control.

assert np.linalg.eigvalsh(
    gram(1, np.pi)
).min() < 0

# ==========================================================
# 5. Representative geometric obstruction
# ==========================================================

radius = 0.5
phase = np.pi

G = gram(radius, phase)

print("\n===== GEOMETRIC OBSTRUCTION EXAMPLE =====")
print("Coherence magnitude:", radius)
print("Cycle phase:", phase)
print("Gram eigenvalues:", np.linalg.eigvalsh(G))
print("Unfrustrated bound:", upper_bound(radius))
print("Optimal phase fidelity:",
      optimum_formula(radius, phase))
print("Fidelity penalty:",
      upper_bound(radius)-optimum_formula(radius, phase))

print("\n===== VERIFICATION SUMMARY =====")
print("Physical configurations:", len(records))
print("Rejected nonphysical configurations:", rejected)
print("Optimization runs:", 8*len(records))
print("Maximum determinant error:", max_det_error)
print("Maximum Kraus error:", max_kraus_error)
print("Maximum Bell fidelity error:", max_bell_error)
print("Maximum optimization error:", max_optimization_error)
print("Maximum upper-bound violation:", max_upper_violation)

result = {
    "checkpoint": "AQS-004",
    "cycle_invariance_verified": True,
    "determinant_identity_verified": True,
    "physical_configurations": len(records),
    "rejected_nonphysical_configurations": rejected,
    "optimization_runs": 8*len(records),
    "max_determinant_error": max_det_error,
    "max_kraus_error": max_kraus_error,
    "max_bell_error": max_bell_error,
    "max_optimization_error": max_optimization_error,
    "max_upper_violation": max_upper_violation,
    "symmetric_formula": "(1+2*r*cos(phi/3))/3",
    "formula_numerically_verified": True,
    "global_analytic_proof_completed": False,
    "arbitrary_cptp_optimality_established": False,
    "novelty_established": False,
    "records": records,
    "runtime_seconds": time.perf_counter()-start
}

output = root / "results/AQS_004_certificate.json"

output.write_text(json.dumps(result, indent=2))

print("\nCertificate:", output)
print("Runtime:", result["runtime_seconds"], "seconds")
print("AQS-004: COMPUTATIONAL VERIFICATION PASS")
print("GLOBAL OPTIMALITY PROOF: PENDING")
print("NOVELTY ESTABLISHED: FALSE")
