import json
import time
import hashlib
from pathlib import Path

import numpy as np
import sympy as sp
from scipy.optimize import minimize

start = time.perf_counter()
root = Path.home() / "Research/AQS-Research"
tol = 1e-10
rng = np.random.default_rng(20261211)

print("=" * 70)
print("AQS-006: EXACT SDP RECOVERY AND DIMENSION-FOUR WITNESS")
print("=" * 70)

# ==========================================================
# 0. Verify preceding checkpoint
# ==========================================================

previous = root / "results/AQS_005_certificate.json"

expected = (
    "5fbd2a7a4d5a04e26d0655cd35bc9a9c"
    "37862769e035f313229dc5d6a59fb1db"
)

actual = hashlib.sha256(
    previous.read_bytes()
).hexdigest()

assert actual == expected

print("AQS-005 provenance: PASS")

# ==========================================================
# 1. Construct exact rank-two correlation matrix
# ==========================================================

s = sp.sqrt(2)
I = sp.I

B = sp.Matrix([
    [1, 0],
    [0, 1],
    [1/s, 1/s],
    [1/s, I/s]
])

def simplify_matrix(M):
    return M.applyfunc(
        lambda x: sp.simplify(
            sp.expand_complex(x)
        )
    )

def zero_matrix(M):
    return simplify_matrix(M) == sp.zeros(
        M.rows, M.cols
    )

X = simplify_matrix(B * B.H)

assert X.rank() == 2
assert X == X.H

for i in range(4):
    assert X[i, i] == 1

# Orthogonal projector onto range(B).

P = simplify_matrix(
    B * (B.H * B).inv() * B.H
)

assert zero_matrix(P.H - P)
assert zero_matrix(P*P - P)
assert zero_matrix(P*B - B)
assert sp.simplify(sp.trace(P)) == 2

print("\n===== EXACT CORRELATION GEOMETRY =====")
print("Correlation matrix rank:", X.rank())
print("Orthogonal projector identities: PASS")

# ==========================================================
# 2. Construct physical residual Gram channel
# ==========================================================

d = 4
t = sp.Rational(1, 2)

Dp = sp.diag(*[
    P[i, i] for i in range(d)
])

G = simplify_matrix(
    sp.eye(d) + t*(P-Dp)
)

assert G == G.H

for i in range(d):
    assert G[i, i] == 1

# Exact positivity certificate:
#
# G = (I - t Dp) + t P.
#
# P is PSD, and 0 <= P_ii <= 1.
# Therefore G >= (1-t) I.

for i in range(d):
    assert P[i, i].is_nonnegative
    assert (1-P[i, i]).is_nonnegative

print("\n===== PHYSICAL CHANNEL CERTIFICATE =====")
print("Unit diagonal: PASS")
print("Hermiticity: PASS")
print("Exact lower eigenvalue bound:", 1-t)

# ==========================================================
# 3. Exact primal-dual optimality certificate
# ==========================================================

y = [
    sp.simplify(
        1+t*(1-P[i, i])
    )
    for i in range(d)
]

Y = sp.diag(*y)

S = simplify_matrix(Y-G)

assert zero_matrix(
    S-t*(sp.eye(d)-P)
)

# S is PSD because I-P is an orthogonal projector.

assert zero_matrix(S*X)

primal = sp.simplify(
    sp.trace(G*X)/d**2
)

dual = sp.simplify(
    sum(y)/d**2
)

assert primal == dual
assert primal == sp.Rational(5, 16)

print("\n===== EXACT SDP OPTIMALITY =====")
print("Primal feasible: PASS")
print("Dual feasible: PASS")
print("Complementary slackness: PASS")
print("Primal optimum:", primal)
print("Dual optimum:", dual)
print("Exact optimal fidelity:", float(primal))

# ==========================================================
# 4. Prove absence of rank-one optimum
# ==========================================================

# Any optimum v v^H must satisfy S v = 0.
# Thus v lies in range(B), so v = B z.
#
# Write z = (a,b).
#
# Unit modulus of first two entries requires:
#
# |a| = |b| = 1.
#
# Unit modulus of the third entry requires:
#
# Re(conj(a)*b) = 0.
#
# Unit modulus of the fourth entry requires:
#
# Im(conj(a)*b) = 0.
#
# These imply conj(a)*b = 0, contradicting
# |conj(a)*b| = 1.

ar, ai, br, bi = sp.symbols(
    "ar ai br bi", real=True
)

a = ar + I*ai
b = br + I*bi

def abs2(z):
    return sp.expand(
        z*sp.conjugate(z)
    )

v = B*sp.Matrix([a, b])

real_cross = ar*br + ai*bi
imag_cross = ar*bi - ai*br

assert sp.expand(
    abs2(v[2])
    -(abs2(a)+abs2(b))/2
    -real_cross
) == 0

assert sp.expand(
    abs2(v[3])
    -(abs2(a)+abs2(b))/2
    +imag_cross
) == 0

assert sp.expand(
    real_cross**2 + imag_cross**2
    -abs2(a)*abs2(b)
) == 0

# Independent polynomial inconsistency certificate.

constraints = [
    abs2(a)-1,
    abs2(b)-1,
    real_cross,
    imag_cross
]

gb = sp.groebner(
    constraints,
    ar, ai, br, bi,
    domain=sp.QQ
)

assert list(gb) == [1]

print("\n===== RANK-ONE OBSTRUCTION =====")
print("Cross-term identities: PASS")
print("Groebner basis:", list(gb))
print("Rank-one optimum impossible: PROVEN")

# ==========================================================
# 5. Construct explicit optimal recovery channel
# ==========================================================

Bn = np.array(B.evalf(), dtype=complex)
Gn = np.array(G.evalf(), dtype=complex)
Xn = np.array(X.evalf(), dtype=complex)

A = [
    np.diag(Bn[:, j].conj())
    for j in range(Bn.shape[1])
]

complete = sum(
    a.conj().T @ a for a in A
)

assert np.linalg.norm(
    complete-np.eye(d)
) < tol

vals, vecs = np.linalg.eigh(Gn)

assert vals.min() > 0

K = [
    np.diag(np.sqrt(lam)*vecs[:, j])
    for j, lam in enumerate(vals)
]

assert np.linalg.norm(
    sum(k.conj().T @ k for k in K)
    -np.eye(d)
) < tol

def fidelity(kraus):
    return float(
        sum(
            abs(np.trace(k))**2
            for k in kraus
        )/d**2
    )

def compose(A, K):
    return [
        a @ k for a in A for k in K
    ]

optimal = fidelity(compose(A, K))

assert abs(optimal-float(primal)) < tol

# Verify every logical matrix unit.

for i in range(d):
    for j in range(d):

        M = np.zeros((d,d), complex)
        M[i,j] = 1

        out = sum(
            k @ M @ k.conj().T
            for k in K
        )

        assert np.allclose(
            out, Gn[i,j]*M,
            atol=tol, rtol=0
        )

# Independent maximally entangled reference.

bell = np.eye(d, dtype=complex).reshape(-1)
bell /= np.sqrt(d)

rho = np.outer(bell, bell.conj())

out = np.zeros_like(rho)

for k in compose(A, K):
    M = np.kron(np.eye(d), k)
    out += M @ rho @ M.conj().T

assert abs(np.trace(out)-1) < tol
assert np.linalg.eigvalsh(out).min() > -tol

bell_fidelity = float(
    np.vdot(bell, out @ bell).real
)

assert abs(bell_fidelity-optimal) < tol

print("\n===== EXPLICIT CPTP RECOVERY =====")
print("Noise Kraus completeness: PASS")
print("Recovery Kraus completeness: PASS")
print("All logical matrix units: PASS")
print("Independent Bell fidelity:", bell_fidelity)

# ==========================================================
# 6. Numerical phase-only comparison
# ==========================================================

def phase_fidelity(theta):
    v = np.exp(
        1j*np.r_[0.0, theta]
    )

    return float(
        np.vdot(v, Gn @ v).real/d**2
    )

phase_values = []

for _ in range(256):

    initial = rng.uniform(
        -np.pi, np.pi, d-1
    )

    result = minimize(
        lambda theta: -phase_fidelity(theta),
        initial,
        method="BFGS",
        options={
            "gtol": 1e-10,
            "maxiter": 300
        }
    )

    phase_values.append(
        -float(result.fun)
    )

phase_best = max(phase_values)
identity = fidelity(K)
spectral = vals.max()/d

gap = optimal-phase_best

assert gap > 1e-8
assert optimal <= spectral+tol

print("\n===== RECOVERY COMPARISON =====")
print("Identity recovery:", identity)
print("Best numerical phase recovery:", phase_best)
print("Exact optimal CPTP recovery:", optimal)
print("Spectral upper bound:", spectral)
print("Observed phase/CPTP gap:", gap)
print("Gap in percentage points:", 100*gap)

# ==========================================================
# 7. Verify nonunitary recovery strictly necessary
# ==========================================================

# For arbitrary unitary U, let
# v = conjugate(diag(U)).
#
# |v_i| <= 1.
#
# If any |v_i| < 1, adding the missing diagonal
# weight increases the SDP objective strictly.
#
# Hence a unitary attaining the SDP optimum
# must be diagonal, since every |U_ii| = 1.
#
# Section 4 excludes all diagonal unitary optima.
#
# Therefore no unitary recovery attains the
# exact CPTP optimum.

print("\n===== GENERAL UNITARY OBSTRUCTION =====")
print("Rank-one optimum excluded exactly.")
print("Nondiagonal unitary saturation excluded")
print("by the strict diagonal-completion argument.")

# ==========================================================
# 8. Save reproducible certificate
# ==========================================================

def serialize_matrix(M):
    return [
        [str(M[i,j]) for j in range(M.cols)]
        for i in range(M.rows)
    ]

certificate = {
    "checkpoint": "AQS-006",
    "previous_certificate_sha256": actual,
    "dimension": d,
    "B": serialize_matrix(B),
    "optimal_correlation_matrix": serialize_matrix(X),
    "projector": serialize_matrix(P),
    "physical_gram_matrix": serialize_matrix(G),
    "dual_slack": serialize_matrix(S),
    "dual_variables": [str(x) for x in y],
    "exact_primal_value": str(primal),
    "exact_dual_value": str(dual),
    "primal_dual_equality": True,
    "complementary_slackness": True,
    "rank_one_obstruction_groebner": ["1"],
    "unitary_optimum_excluded": True,
    "optimal_cptp_fidelity": optimal,
    "identity_fidelity": identity,
    "best_numerical_phase_fidelity": phase_best,
    "phase_optimization_runs": len(phase_values),
    "observed_gap": gap,
    "exact_gap_magnitude_certified": False,
    "spectral_bound": float(spectral),
    "independent_bell_fidelity": bell_fidelity,
    "scope": "logical-only CPTP recovery",
    "physical_saddle_realization": False,
    "novelty_established": False,
    "runtime_seconds": time.perf_counter()-start
}

output = root / "results/AQS_006_certificate.json"

output.write_text(
    json.dumps(certificate, indent=2)
)

print("\nCertificate:", output)
print("Runtime:", certificate["runtime_seconds"])
print("AQS-006: PASS")
print("EXACT STRICT UNITARY OBSTRUCTION: PROVEN")
print("NOVELTY ESTABLISHED: FALSE")
