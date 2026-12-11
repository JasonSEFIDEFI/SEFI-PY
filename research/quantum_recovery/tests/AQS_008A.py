import json
import hashlib
import time
from pathlib import Path

import numpy as np
from scipy.linalg import expm
from scipy.special import factorial

start = time.perf_counter()
root = Path.home() / "Research/AQS-Research"
tol = 1e-10

print("=" * 70)
print("AQS-008A: PHYSICAL SADDLE RESIDUAL CHANNELS")
print("=" * 70)

# 1. Verify preceding mathematical checkpoint.

previous = root / "results/AQS_007_certificate.json"

expected = (
    "277b9ba4997cb63338be4fbf2d0c71bcf"
    "84b971a0c5ba46ffdfa274560cdb82f"
)

actual = hashlib.sha256(
    previous.read_bytes()
).hexdigest()

assert actual == expected

print("AQS-007 provenance: PASS")

# 2. Original prescribed saddle geometry.
#
# Dimensionless units:
# hbar = M = k = omega = 1.
#
# Coherent displacement a = h / sqrt(2).

J0 = 0.1
alpha = 0.25
beta = 0.15

labels = np.array([
    [0.0, 0.0],
    [1.0, 0.0],
    [0.0, 1.0],
    [1.0, 1.0]
])

x, y = labels.T

J1 = J0 + alpha*x*x/np.sqrt(2)
J2 = J0 + beta*y*y/np.sqrt(2)

h1 = -2*J1
h2 = -2*J2

hZ = (h2-h1)/np.sqrt(2)
hB = (h2+h1)/np.sqrt(2)

assert np.allclose(
    hZ, alpha*x*x-beta*y*y,
    atol=tol, rtol=0
)

assert np.allclose(
    hB,
    -2*np.sqrt(2)*J0-alpha*x*x-beta*y*y,
    atol=tol, rtol=0
)

a = np.column_stack([h1,h2])/np.sqrt(2)
d = len(a)

print("\n===== ORIGINAL SADDLE GEOMETRY =====")

for i in range(d):
    print(
        "Label:", i,
        "design:", labels[i],
        "saddle:", hZ[i],
        "companion:", hB[i]
    )

print("Force/displacement identities: PASS")

# 3. Coherent-state Gram convention:
#
# Gamma_bc = <chi_c | chi_b>.

def coherent_gram(z, phase):

    norms = np.sum(abs(z)**2,axis=1)

    exponent = (
        -0.5*(norms[:,None]+norms[None,:])
        + z@z.conj().T
        + 1j*(phase[:,None]-phase[None,:])
    )

    return np.exp(exponent)

def validate_gram(G):

    assert np.allclose(
        G,G.conj().T,
        atol=tol,rtol=0
    )

    assert np.allclose(
        np.diag(G),1,
        atol=tol,rtol=0
    )

    assert np.linalg.eigvalsh(G).min() >= -tol

def fidelity(G):

    return float(G.sum().real/d**2)

def remove_phase(G,phase):

    u = np.exp(-1j*phase)

    return u[:,None]*G*u.conj()[None,:]

def cycle_products(G):

    values = []

    for i in range(d):
        for j in range(i+1,d):
            for k in range(j+1,d):

                values.append(
                    G[i,j]*G[j,k]*G[k,i]
                )

    return np.array(values)

# 4. Common Weyl displacement.
#
# E = D(a) Pi.
#
# E^dagger D(z) E
# = exp(2i Im(z dot conj(a))) D(-z).
#
# All residual states coincide up to known phases.

rng = np.random.default_rng(20261211)

weyl_tests = 0
max_weyl_error = 0.0

for _ in range(256):

    z = (
        rng.normal(size=2)
        + 1j*rng.normal(size=2)
    )*0.5

    phase = 2*np.imag(
        a.conj()@z
    )

    residuals = np.tile(-z,(d,1))

    G = coherent_gram(
        residuals,phase
    )

    validate_gram(G)

    corrected = remove_phase(G,phase)

    err = np.max(
        abs(corrected-np.ones((d,d)))
    )

    max_weyl_error = max(
        max_weyl_error,float(err)
    )

    assert err < tol

    weyl_tests += 1

print("\n===== COMMON WEYL DISTURBANCES =====")
print("Fixed disturbance configurations:",weyl_tests)
print("Exact phase-corrected recovery: PASS")
print("Maximum discrepancy:",max_weyl_error)

# 5. Common fixed oscillator rotation.
#
# R(theta) = exp(-i theta N).
#
# E^dagger R E |0>
# = exp(-i ||a||^2 sin(theta))
#   |(1-exp(-i theta))a>.

def rotation_residual(theta):

    z = (1-np.exp(-1j*theta))*a

    phase = (
        -np.sum(abs(a)**2,axis=1)
        *np.sin(theta)
    )

    return z,phase

records = []

max_rotation_error = 0.0
max_cycle_imag = 0.0
max_magnitude_bound_error = 0.0

for theta in np.linspace(0,2*np.pi,257):

    z,phase = rotation_residual(theta)

    G = coherent_gram(z,phase)

    validate_gram(G)

    corrected = remove_phase(G,phase)

    # Independent geometric magnitude formula.

    distances = np.sum(
        abs(a[:,None,:]-a[None,:,:])**2,
        axis=2
    )

    expected_G = np.exp(
        -(1-np.cos(theta))*distances
    )

    err = np.max(abs(corrected-expected_G))

    max_rotation_error = max(
        max_rotation_error,float(err)
    )

    assert err < tol

    cycles = cycle_products(G)

    assert np.min(cycles.real) > 0

    err = np.max(abs(cycles.imag))

    max_cycle_imag = max(
        max_cycle_imag,float(err)
    )

    assert err < tol

    # Every feasible recovery correlation matrix
    # has entries of magnitude at most one.
    #
    # Therefore sum(abs(G))/d^2 is a universal
    # upper bound, attained by phase correction.

    upper = float(np.abs(G).sum()/d**2)
    corrected_fidelity = fidelity(corrected)

    err = abs(upper-corrected_fidelity)

    max_magnitude_bound_error = max(
        max_magnitude_bound_error,err
    )

    assert err < tol

    records.append({
        "theta":float(theta),
        "identity_fidelity":fidelity(G),
        "exact_optimal_fidelity":upper,
        "phase_corrected_fidelity":
            corrected_fidelity,
        "nonunitary_advantage":0.0
    })

print("\n===== FIXED ROTATION GEOMETRY =====")
print("Rotation configurations:",len(records))
print("Gauge-real positive Gram matrices: PASS")
print("Closed-cycle frustration absent: PASS")
print("Phase recovery attains CPTP bound: PASS")

# 6. Independent finite-Fock verification.
#
# Evaluate actual encoder and decoder matrices,
# without using the residual-state formula.

def oscillator_operators(n):

    annihilation = np.diag(
        np.sqrt(np.arange(1,n)),1
    ).astype(complex)

    creation = annihilation.conj().T

    Q = (annihilation+creation)/np.sqrt(2)

    N = np.diag(np.arange(n))

    parity = np.diag(
        (-1.0)**np.arange(n)
    )

    return annihilation,creation,Q,N,parity

def coherent_state(z,n):

    k = np.arange(n)

    return (
        np.exp(-abs(z)**2/2)
        * z**k
        / np.sqrt(factorial(k))
    )

def fock_rotation_test(n):

    ann,cre,Q,N,parity = (
        oscillator_operators(n)
    )

    vacuum = np.zeros(n,complex)
    vacuum[0] = 1

    max_state_error = 0.0
    max_gram_error = 0.0

    for theta in [
        0.0,0.25,0.8,
        np.pi/2,np.pi,2*np.pi
    ]:

        R = np.diag(
            np.exp(-1j*theta*np.arange(n))
        )

        z,phase = rotation_residual(theta)

        numerical_states = []

        for b in range(d):

            residual = np.array([1.0+0j])

            for mode in range(2):

                J = [J1[b],J2[b]][mode]

                # Direct forced-oscillator
                # Hamiltonian evolution.

                H = (
                    N+0.5*np.eye(n)+J*Q
                )

                E = expm(-1j*np.pi*H)

                state = (
                    E.conj().T@R@E@vacuum
                )

                residual = np.kron(
                    residual,state
                )

            analytic = (
                np.exp(1j*phase[b])
                *np.kron(
                    coherent_state(z[b,0],n),
                    coherent_state(z[b,1],n)
                )
            )

            err = np.linalg.norm(
                residual-analytic
            )

            max_state_error = max(
                max_state_error,float(err)
            )

            numerical_states.append(residual)

        states = np.array(numerical_states)

        numerical_G = (
            states@states.conj().T
        )

        analytic_G = coherent_gram(z,phase)

        err = np.max(
            abs(numerical_G-analytic_G)
        )

        max_gram_error = max(
            max_gram_error,float(err)
        )

    return max_state_error,max_gram_error

print("\n===== INDEPENDENT FOCK VERIFICATION =====")

fock_records = []

for n in [8,16,24,32]:

    state_error,gram_error = (
        fock_rotation_test(n)
    )

    print(
        "Cutoff:",n,
        "state error:",state_error,
        "Gram error:",gram_error
    )

    fock_records.append({
        "cutoff":n,
        "max_state_error":state_error,
        "max_gram_error":gram_error
    })

assert fock_records[-1]["max_state_error"] < 1e-9
assert fock_records[-1]["max_gram_error"] < 1e-9

# 7. Limiting cases.

z,phase = rotation_residual(0.0)
G = coherent_gram(z,phase)

assert abs(fidelity(G)-1) < tol

z,phase = rotation_residual(np.pi)
G = coherent_gram(z,phase)

half_rotation_fidelity = float(
    np.abs(G).sum()/d**2
)

assert half_rotation_fidelity < 1

print("\n===== LIMITING CASES =====")
print("Zero rotation: exact recovery")
print("Half rotation optimum:",
      half_rotation_fidelity)

# 8. Preserve certificate.

result = {
    "checkpoint":"AQS-008A",
    "previous_certificate_sha256":actual,
    "source_commit":
        "cfb09bd14cdd97e31185a3328c46174ccb279b31",
    "geometry":"prescribed two-mode saddle encoder",
    "dimensionless_units":True,
    "design_labels":labels.tolist(),
    "J0":J0,
    "alpha":alpha,
    "beta":beta,
    "saddle_displacements":hZ.tolist(),
    "companion_displacements":hB.tolist(),
    "weyl_configurations":weyl_tests,
    "rotation_configurations":len(records),
    "max_weyl_error":max_weyl_error,
    "max_rotation_error":max_rotation_error,
    "max_cycle_imaginary_part":max_cycle_imag,
    "max_magnitude_bound_error":
        max_magnitude_bound_error,
    "fixed_rotation_phase_recovery_optimal":True,
    "fixed_rotation_nonunitary_advantage":False,
    "half_rotation_optimal_fidelity":
        half_rotation_fidelity,
    "fock_convergence":fock_records,
    "scope":
        "known fixed common disturbances; vacuum auxiliary",
    "random_disturbance_mixture_tested":False,
    "hardware_validation":False,
    "novelty_established":False,
    "records":records,
    "runtime_seconds":time.perf_counter()-start
}

output = root/"results/AQS_008A_certificate.json"

output.write_text(json.dumps(result,indent=2))

print("\n===== VERIFICATION SUMMARY =====")
print("Maximum Weyl error:",max_weyl_error)
print("Maximum rotation error:",max_rotation_error)
print("Maximum cycle imaginary part:",max_cycle_imag)
print("Maximum recovery bound error:",
      max_magnitude_bound_error)
print("Certificate:",output)
print("Runtime:",result["runtime_seconds"])
print("AQS-008A: PASS")
print("FIXED ROTATION NO-GO: VERIFIED")
print("NOVELTY ESTABLISHED: FALSE")
