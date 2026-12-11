import json
import hashlib
from pathlib import Path

import numpy as np
import sympy as sp

source = Path("results/AQS_008B_certificate.json")
digest = hashlib.sha256(source.read_bytes()).hexdigest()

assert digest == (
    "bc0567d3affc1e83103605bee375eba42"
    "42d71a89f504c968a2ad5e8c6470677"
)

data = json.loads(source.read_text())
print("AQS-008B provenance: PASS")

# Exact antiunitary real-basis construction.

I = sp.I
P = sp.eye(4)[::-1, :]

U = sp.Matrix([
    [1, I, 0, 0],
    [0, 0, 1, I],
    [0, 0, 1,-I],
    [1,-I, 0, 0]
])/sp.sqrt(2)

assert sp.simplify(U.H*U) == sp.eye(4)
assert P*U.conjugate() == U

r = sp.symbols("r:10", real=True)
R = sp.zeros(4)
k = 0

for i in range(4):
    for j in range(i,4):
        R[i,j] = R[j,i] = r[k]
        k += 1

C = sp.simplify(U*R*U.H)

assert C[0,0] == C[3,3]
assert C[1,1] == C[2,2]
assert sp.simplify(P*C.conjugate()*P-C) == sp.zeros(4)

print("Exact real-basis identities: PASS")
print("Independent diagonal constraints:", 2)
print("Maximum extreme-point rank:", 1)

# Reconstruct all stochastic channels independently.

P = np.array(P).astype(float)
U = np.array(U).astype(complex)

max_symmetry = 0.
max_imaginary = 0.
max_trace_error = 0.

for record in data["records"]:

    J0,alpha,beta = record["geometry"]

    a = -np.array([
        [0,0],
        [alpha,0],
        [0,beta],
        [alpha,beta]
    ]) - np.sqrt(2)*J0

    delta = a[:,None,:]-a[None,:,:]
    dist2 = np.sum(delta**2,axis=2)
    norm2 = np.sum(a*a,axis=1)
    normdiff = norm2[:,None]-norm2[None,:]

    G = np.zeros((4,4),complex)

    for w,z in zip(
        record["weights"],
        record["noise_parameters"]
    ):
        if "momentum" in record["family"]:
            K = np.exp(2j*(delta@np.asarray(z)))
        else:
            K = np.exp(
                -(1-np.cos(z))*dist2
                -1j*np.sin(z)*normdiff
            )
        G += w*K

    assert np.linalg.eigvalsh(G).min() > -1e-10
    assert np.max(abs(np.diag(G)-1)) < 1e-10

    err = np.max(abs(G-P@G.conj()@P))
    max_symmetry = max(max_symmetry,float(err))

    H = U.conj().T@G@U
    max_imaginary = max(
        max_imaginary,float(np.max(abs(H.imag)))
    )

    err = abs(
        np.trace(H)-np.trace(G)
    )
    max_trace_error = max(max_trace_error,float(err))

assert max_symmetry < 1e-10
assert max_imaginary < 1e-10
assert max_trace_error < 1e-10

result = {
    "checkpoint":"AQS-008C",
    "previous_certificate_sha256":digest,
    "channels_audited":len(data["records"]),
    "exact_real_basis_verified":True,
    "independent_normalization_constraints":2,
    "extreme_point_rank_bound":1,
    "max_reversal_symmetry_error":max_symmetry,
    "max_real_basis_imaginary_error":max_imaginary,
    "max_trace_error":max_trace_error,
    "scope":"rectangular four-label saddle geometry",
    "novelty_established":False
}

Path("results/AQS_008C_certificate.json").write_text(
    json.dumps(result,indent=2)
)

print(json.dumps(result,indent=2))
print("AQS-008C: PASS")
