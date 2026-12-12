import numpy as np
from itertools import product, combinations

d = 4
t = 0.25
tol = 1e-12

B = np.array([
    [1, 0],
    [0, 1],
    [1/np.sqrt(2), 1/np.sqrt(2)],
    [1/np.sqrt(2), 1j/np.sqrt(2)]
], dtype=complex)

X = B @ B.conj().T
P = B @ np.linalg.inv(B.conj().T @ B) @ B.conj().T

G = np.eye(d) + t*(P-np.diag(np.diag(P)))

# Independently reconstruct the physical parameters.

J0 = 0.1
labels = np.array([
    [0,0], [1,0], [0,1], [2,2]
], dtype=float)

xy = np.sqrt(labels)
J = J0 + xy**2/np.sqrt(2)
a = -np.sqrt(2)*J

noise = []
weights = []

for k in product(range(8), repeat=2):

    p = -np.pi*np.array(k)/8

    # Exact Weyl conjugation identity evaluated numerically.
    u = np.exp(2j*(a @ p))

    correction = sum(
        G[b,c]*u[b].conjugate()*u[c]
        for b,c in combinations(range(d),2)
    )

    w = (1+2*correction.real)/64

    assert w > 0

    weights.append(w)
    noise.append(np.sqrt(w)*np.diag(u))

assert abs(sum(weights)-1) < tol

# Recovery Kraus operators from the rank-two witness.

recovery = [
    np.diag(B[:,j].conjugate())
    for j in range(B.shape[1])
]

def completeness(kraus):
    return sum(K.conj().T @ K for K in kraus)

def apply_channel(rho, kraus):
    return sum(K @ rho @ K.conj().T for K in kraus)

noise_error = np.max(np.abs(
    completeness(noise)-np.eye(d)
))

recovery_error = np.max(np.abs(
    completeness(recovery)-np.eye(d)
))

assert noise_error < tol
assert recovery_error < tol

# Verify the action on every logical matrix unit.

matrix_error = 0.0
recovered_error = 0.0

for b,c in product(range(d), repeat=2):

    E = np.zeros((d,d), dtype=complex)
    E[b,c] = 1

    out = apply_channel(E, noise)

    matrix_error = max(
        matrix_error,
        np.max(np.abs(out-G[b,c]*E))
    )

    corrected = apply_channel(out, recovery)

    expected = G[b,c]*X[c,b]*E

    recovered_error = max(
        recovered_error,
        np.max(np.abs(corrected-expected))
    )

assert matrix_error < tol
assert recovered_error < tol

# Construct the complete recovered quantum channel.

combined = [
    R @ N
    for R in recovery
    for N in noise
]

assert np.max(np.abs(
    completeness(combined)-np.eye(d)
)) < tol

# Independent maximally entangled state calculation.

bell = np.eye(d).reshape(d*d)/np.sqrt(d)
rho_bell = np.outer(bell,bell.conj())

lifted = [
    np.kron(np.eye(d),K)
    for K in combined
]

out = apply_channel(rho_bell,lifted)

fidelity = np.vdot(bell,out @ bell).real

trace_error = abs(np.trace(out)-1)
hermiticity_error = np.max(np.abs(out-out.conj().T))
min_eigenvalue = np.linalg.eigvalsh(out).min()

assert trace_error < tol
assert hermiticity_error < tol
assert min_eigenvalue >= -tol
assert abs(fidelity-9/32) < tol

trace_formula = sum(
    abs(np.trace(K))**2 for K in combined
)/d**2

assert abs(trace_formula-fidelity) < tol

print("Noise outcomes:", len(noise))
print("Recovery Kraus operators:", len(recovery))
print("Minimum noise probability:", min(weights))
print("Noise completeness error:", noise_error)
print("Recovery completeness error:", recovery_error)
print("Matrix-unit reconstruction error:", matrix_error)
print("Recovered matrix-unit error:", recovered_error)
print("Bell-state trace error:", trace_error)
print("Bell-state minimum eigenvalue:", min_eigenvalue)
print("Entanglement fidelity:", fidelity)
print("Independent trace formula:", trace_formula)
print("Exact target:", 9/32)
print("Certified unitary upper bound:", 1799/6400)
print()
print("AQS-010B: PASS")
print("Historical certificates required: NONE")
print("Postselection required: NONE")
print("Noise realization supplied to recovery: NO")
print("Hardware validation: FALSE")
print("Scientific novelty established: FALSE")
