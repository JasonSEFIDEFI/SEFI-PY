import time
import numpy as np
from scipy.linalg import expm, eigh
from itertools import product, combinations

start = time.perf_counter()

d = 4
t = 0.25
J0 = 0.1

labels = np.array([
    [0,0], [1,0], [0,1], [2,2]
], dtype=float)

J = J0 + labels/np.sqrt(2)

B = np.array([
    [1,0],
    [0,1],
    [1,1],
    [1,1j]
], dtype=complex)

B[2:] /= np.sqrt(2)

X = B @ B.conj().T
P = B @ np.linalg.inv(B.conj().T @ B) @ B.conj().T

G = np.eye(d) + t*(P-np.diag(np.diag(P)))

# Construct the prescribed noise distribution
# independently of the oscillator simulation.

samples = []

for k in product(range(8), repeat=2):

    k = np.array(k)
    u = np.exp(2j*np.pi*(labels @ k)/8)

    w = (
        1+2*sum(
            (G[b,c]*u[b].conjugate()*u[c]).real
            for b,c in combinations(range(d),2)
        )
    )/64

    assert w > 0

    p = -np.pi*k/8
    samples.append((p,w))

assert abs(sum(w for _,w in samples)-1) < 1e-12

def simulate(cutoff):

    annihilation = np.diag(
        np.sqrt(np.arange(1,cutoff)),1
    )

    creation = annihilation.T

    Q = (annihilation+creation)/np.sqrt(2)

    N = np.diag(np.arange(cutoff))

    H0 = N+0.5*np.eye(cutoff)

    vacuum = np.zeros(cutoff,dtype=complex)
    vacuum[0] = 1

    # Construct actual forced oscillator propagators.

    encoders = {}

    for force in np.unique(J):

        H = H0+force*Q
        energies, vectors = eigh(H)

        E = (
            vectors*np.exp(-1j*np.pi*energies)
        ) @ vectors.conj().T

        encoders[force] = E

    # D(i*p) = exp(i*sqrt(2)*p*Q).

    kicks = {}

    for p in range(8):

        momentum = -np.pi*p/8

        kicks[p] = expm(
            1j*np.sqrt(2)*momentum*Q
        )

    # Cache one-mode residual states.
    # The two-mode Hamiltonian is separable.

    residual = {}
    max_norm_error = 0.0

    for force,E in encoders.items():

        encoded = E @ vacuum

        for k,W in kicks.items():

            state = E.conj().T @ W @ encoded

            residual[force,k] = state

            max_norm_error = max(
                max_norm_error,
                abs(np.vdot(state,state)-1)
            )

    reconstructed = np.zeros(
        (d,d),dtype=complex
    )

    for (k1,k2),(_,w) in zip(
        product(range(8),repeat=2),
        samples
    ):

        states = []

        for b in range(d):

            left = residual[J[b,0],k1]
            right = residual[J[b,1],k2]

            states.append(np.kron(left,right))

        states = np.array(states)

        gram = states @ states.conj().T

        reconstructed += w*gram

    gram_error = np.max(
        np.abs(reconstructed-G)
    )

    fidelity = np.trace(
        reconstructed @ X
    ).real/d**2

    fidelity_error = abs(fidelity-9/32)

    min_eigenvalue = np.linalg.eigvalsh(
        reconstructed
    ).min()

    diagonal_error = np.max(
        np.abs(np.diag(reconstructed)-1)
    )

    assert max_norm_error < 1e-10
    assert diagonal_error < 1e-10
    assert min_eigenvalue >= -1e-10

    return (
        gram_error,
        fidelity,
        fidelity_error,
        max_norm_error
    )

print("Independent forced oscillator evolution")
print("Noise outcomes:",len(samples))
print()

results = []

for cutoff in [8,16,24,32,48,64]:

    result = simulate(cutoff)
    results.append(result)

    error,fidelity,ferr,nerr = result

    print(
        f"Cutoff={cutoff:2d} "
        f"Gram error={error:.6e} "
        f"Fidelity={fidelity:.12f} "
        f"Fidelity error={ferr:.6e} "
        f"Norm error={nerr:.6e}",
        flush=True
    )

final_error,final_fidelity,final_ferr,_ = results[-1]

assert final_error < 1e-8
assert final_ferr < 1e-8

assert abs(
    results[-1][1]-results[-2][1]
) < 1e-8

assert final_fidelity > 1799/6400

print()
print("Oscillator convergence: PASS")
print("Target Gram reconstruction: PASS")
print("Target recovery fidelity: PASS")
print("Final fidelity:",final_fidelity)
print("Runtime:",time.perf_counter()-start)
print()
print("AQS-010D: PASS")
print("Analytical Weyl identity used for evolution: NO")
print("Historical certificates required: NONE")
print("Hardware validation: FALSE")
print("Scientific novelty established: FALSE")
