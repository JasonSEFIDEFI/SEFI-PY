import ast
import json
import hashlib
from pathlib import Path

import numpy as np
import sympy as s

source = Path("results/AQS_008H_input.json")
digest = hashlib.sha256(source.read_bytes()).hexdigest()

assert digest == "b95eb6de3cf069906c9e6f21c9c7e4122fa003ea49e893749363bc931a3a4ada"

c = json.loads(source.read_text())
print("AQS-008E/G provenance: PASS")

d = 4
tol = 1e-12
labels = np.array(c["integer_labels"], dtype=float)
x = np.sqrt(labels)

# Reconstruct the original forced oscillator encoder.
J = 0.1 + x**2 / np.sqrt(2)
h = -2*J
a = h / np.sqrt(2)

# Construct the physical momentum noise Kraus operators.
K = []
G = np.zeros((d,d), complex)
total = 0.

for key,value in c["weights"].items():
    k = np.array(ast.literal_eval(key))
    w = float(s.sympify(value))
    p = -np.pi*k/8

    assert w >= float(s.sympify(c["probability_lower_bound"]))-tol

    u = np.exp(2j*(a@p))
    K.append(np.sqrt(w)*np.diag(u))
    G += w*np.outer(u,u.conj())
    total += w

assert abs(total-1) < tol

target = np.array([
    [complex(s.sympify(v)) for v in row]
    for row in c["gram"]
])

gram_error = np.max(abs(G-target))
assert gram_error < tol

print("Independent physical parameter reconstruction: PASS")
print("Gram reconstruction error:",gram_error)

# Construct the optimal logical recovery.
B = np.array([
    [1,0],
    [0,1],
    [1,1],
    [1,1j]
],complex)

B[2:] /= np.sqrt(2)

A = [np.diag(B[:,j].conj()) for j in range(2)]

def tp_error(ops):
    return np.max(abs(
        sum(M.conj().T@M for M in ops)-np.eye(d)
    ))

noise_tp = tp_error(K)
recovery_tp = tp_error(A)

assert noise_tp < tol
assert recovery_tp < tol

print("Noise trace preservation: PASS")
print("Recovery trace preservation: PASS")

# Independently propagate all logical matrix units.
matrix_error = 0.

for b in range(d):
    for j in range(d):
        E = np.zeros((d,d),complex)
        E[b,j] = 1

        actual = sum(M@E@M.conj().T for M in K)
        expected = G[b,j]*E

        matrix_error = max(
            matrix_error,
            float(np.max(abs(actual-expected)))
        )

assert matrix_error < tol

# Direct maximally entangled state propagation.
bell = np.eye(d).reshape(-1)/np.sqrt(d)
rho = np.outer(bell,bell.conj())
identity = np.eye(d)

def apply_channel(rho,ops):
    out = np.zeros_like(rho,dtype=complex)
    for M in ops:
        L = np.kron(identity,M)
        out += L@rho@L.conj().T
    return out

noisy = apply_channel(rho,K)
recovered = apply_channel(noisy,A)

fidelity = float(np.vdot(
    bell,recovered@bell
).real)

assert abs(np.trace(recovered)-1) < tol
assert np.linalg.eigvalsh(recovered).min() > -tol
assert abs(fidelity-9/32) < tol

result = {
    "checkpoint":"AQS-008H",
    "previous_certificate_sha256":digest,
    "momentum_outcomes":len(K),
    "recovery_kraus_count":len(A),
    "gram_error":float(gram_error),
    "noise_tp_error":float(noise_tp),
    "recovery_tp_error":float(recovery_tp),
    "matrix_unit_error":matrix_error,
    "bell_fidelity":fidelity,
    "exact_expected_fidelity":"9/32",
    "strict_unitary_upper_bound":"1799/6400",
    "hardware_validation":False,
    "novelty_established":False
}

Path("results/AQS_008H_certificate.json").write_text(
    json.dumps(result,indent=2)
)

print(json.dumps(result,indent=2))
print("AQS-008H: PASS")
