import json
import hashlib
import time
from pathlib import Path
from itertools import combinations

import numpy as np
from scipy.optimize import minimize

start = time.perf_counter()
root = Path.home() / "Research/AQS-Research"
rng = np.random.default_rng(20261211)
tol = 1e-10

print("=" * 70)
print("AQS-008B: STOCHASTIC SADDLE RESIDUAL CHANNELS")
print("=" * 70)

# ==========================================================
# 1. Provenance
# ==========================================================

previous = root / "results/AQS_008A_certificate.json"

expected = (
    "80ff959869423aaf89a0ff9e692f3bb491"
    "8f3f2429407d310fc484f08170ff31"
)

actual = hashlib.sha256(
    previous.read_bytes()
).hexdigest()

assert actual == expected

print("AQS-008A provenance: PASS")

# ==========================================================
# 2. Original saddle geometry
# ==========================================================

labels = np.array([
    [0., 0.],
    [1., 0.],
    [0., 1.],
    [1., 1.]
])

d = len(labels)

def geometry(J0, alpha, beta):

    x, y = labels.T

    J1 = J0 + alpha*x*x/np.sqrt(2)
    J2 = J0 + beta*y*y/np.sqrt(2)

    return -np.sqrt(2)*np.column_stack([J1,J2])

a0 = geometry(0.1,0.25,0.15)

# ==========================================================
# 3. Residual channel utilities
# ==========================================================

def coherent_gram(z, phase):

    norms = np.sum(abs(z)**2,axis=1)

    return np.exp(
        -0.5*(norms[:,None]+norms[None,:])
        + z@z.conj().T
        + 1j*(phase[:,None]-phase[None,:])
    )

def weyl_gram(a,z):

    phase = 2*np.imag(a.conj()@z)

    u = np.exp(1j*phase)

    return np.outer(u,u.conj())

def rotation_gram(a,theta):

    z = (1-np.exp(-1j*theta))*a

    phase = (
        -np.sum(abs(a)**2,axis=1)
        *np.sin(theta)
    )

    return coherent_gram(z,phase)

def mixture(grams,weights):

    weights = np.asarray(weights,float)

    assert np.min(weights) >= 0
    assert abs(weights.sum()-1) < tol

    return sum(
        w*G for w,G in zip(weights,grams)
    )

def validate(G):

    assert np.max(abs(G-G.conj().T)) < tol
    assert np.max(abs(np.diag(G)-1)) < tol
    assert np.linalg.eigvalsh(G).min() >= -tol

def cycles(G):

    out = []

    for i,j,k in combinations(range(d),3):

        product = G[i,j]*G[j,k]*G[k,i]

        out.append({
            "labels":[i,j,k],
            "magnitude":float(abs(product)),
            "phase":float(np.angle(product)),
            "imaginary":float(product.imag)
        })

    return out

def frustration(G):

    valid = [
        abs(c["phase"])
        for c in cycles(G)
        if c["magnitude"] > 1e-8
    ]

    return max(valid,default=0.)

def fidelity(G):

    return float(G.sum().real/d**2)

# ==========================================================
# 4. Exact stochastic phase-frustration witness
# ==========================================================
#
# Momentum kicks: zero with probability 3/4,
# and a fixed kick with probability 1/4.
#
# Choose the kick so that the two design increments
# each generate a logical phase difference pi/2.
#
# Branch phases, up to a common phase:
# [0, pi/2, pi/2, pi].
#
# Triangle (0,1,3) then has cycle product
# 1/4 - 3i/16.

increments = np.array([
    a0[1,0]-a0[0,0],
    a0[2,1]-a0[0,1]
])

momentum = np.pi/(4*increments)

z = 1j*momentum

G_exact = mixture(
    [np.eye(d)*0+1,weyl_gram(a0,z)],
    [0.75,0.25]
)

validate(G_exact)

product = (
    G_exact[0,1]
    *G_exact[1,3]
    *G_exact[3,0]
)

expected_product = 0.25-3j/16

assert abs(product-expected_product) < tol

print("\n===== STOCHASTIC FRUSTRATION WITNESS =====")
print("Momentum kick:",momentum)
print("Cycle product:",product)
print("Expected cycle product:",expected_product)
print("Cycle phase:",np.angle(product))
print("Exact nonzero cycle phase: PASS")

# ==========================================================
# 5. Independent Kraus and Bell-state verification
# ==========================================================

def gram_kraus(G):

    vals,vecs = np.linalg.eigh(G)

    assert vals.min() >= -tol

    return [
        np.diag(np.sqrt(max(v,0))*vecs[:,j])
        for j,v in enumerate(vals)
        if v > 1e-15
    ]

def recovery_kraus(V):

    return [
        np.diag(V[:,j].conj())
        for j in range(V.shape[1])
    ]

def completeness(K):

    return np.linalg.norm(
        sum(k.conj().T@k for k in K)
        -np.eye(d)
    )

def kraus_fidelity(A,K):

    return float(sum(
        abs(np.trace(a@k))**2
        for a in A for k in K
    )/d**2)

def bell_fidelity(A,K):

    bell = np.eye(d,dtype=complex).reshape(-1)
    bell /= np.sqrt(d)

    return float(sum(
        abs(np.vdot(
            bell,np.kron(np.eye(d),a@k)@bell
        ))**2
        for a in A for k in K
    ))

K = gram_kraus(G_exact)

assert completeness(K) < tol

assert abs(
    fidelity(G_exact)
    -kraus_fidelity([np.eye(d)],K)
) < tol

assert abs(
    fidelity(G_exact)
    -bell_fidelity([np.eye(d)],K)
) < tol

# Compare with direct random-unitary channel.

phase = 2*np.imag(a0.conj()@z)

U = np.diag(np.exp(1j*phase))

direct = [
    np.sqrt(0.75)*np.eye(d),
    np.sqrt(0.25)*U
]

assert completeness(direct) < tol

for i in range(d):
    for j in range(d):

        M = np.zeros((d,d),complex)
        M[i,j] = 1

        out = sum(
            k@M@k.conj().T for k in direct
        )

        assert np.max(
            abs(out-G_exact[i,j]*M)
        ) < tol

print("Independent random-unitary channel: PASS")
print("All logical matrix units: PASS")
print("Independent Bell fidelity: PASS")

# ==========================================================
# 6. Generate stochastic noise families
# ==========================================================

records = []
candidates = []

families = [
    "symmetric_momentum",
    "asymmetric_momentum",
    "symmetric_rotation",
    "asymmetric_rotation"
]

geometries = [
    (0.1,0.25,0.15),
    (0.1,0.75,0.45),
    (0.1,1.50,0.90),
    (0.3,2.00,1.50),
    (0.5,3.00,2.00)
]

print("\n===== STOCHASTIC CHANNEL SURVEY =====")

for params in geometries:

    a = geometry(*params)

    for family in families:

        local_frustrated = 0
        local_max_phase = 0.

        for _ in range(128):

            if "momentum" in family:

                p = rng.normal(size=2)*2

                if family == "symmetric_momentum":

                    disturbances = [1j*p,-1j*p]
                    weights = [0.5,0.5]

                else:

                    disturbances = [
                        np.zeros(2,complex),
                        1j*p,
                        1j*rng.normal(size=2)*2
                    ]

                    weights = rng.dirichlet(
                        np.ones(3)
                    )

                G = mixture(
                    [weyl_gram(a,z)
                     for z in disturbances],
                    weights
                )

                noise_parameters = [
                    z.imag.tolist()
                    for z in disturbances
                ]

            else:

                theta = rng.uniform(0,np.pi)

                if family == "symmetric_rotation":

                    disturbances = [theta,-theta]
                    weights = [0.5,0.5]

                else:

                    disturbances = [
                        0.,
                        theta,
                        rng.uniform(-np.pi,np.pi)
                    ]

                    weights = rng.dirichlet(
                        np.ones(3)
                    )

                G = mixture(
                    [rotation_gram(a,theta)
                     for theta in disturbances],
                    weights
                )

                noise_parameters = [
                    float(x) for x in disturbances
                ]

            validate(G)

            phi = frustration(G)

            if phi > 1e-6:
                local_frustrated += 1

            local_max_phase = max(
                local_max_phase,phi
            )

            spectral = float(
                np.linalg.eigvalsh(G)[-1]/d
            )

            magnitude = float(
                np.abs(G).sum()/d**2
            )

            record = {
                "family":family,
                "geometry":list(params),
                "noise_parameters":noise_parameters,
                "weights":list(map(float,weights)),
                "max_cycle_phase":phi,
                "identity_fidelity":fidelity(G),
                "spectral_bound":spectral,
                "magnitude_bound":magnitude
            }

            records.append(record)

            if phi > 1e-6:
                candidates.append((record,G))

        print(
            family,
            "geometry:",params,
            "frustrated:",local_frustrated,
            "/128",
            "max phase:",local_max_phase
        )

# ==========================================================
# 7. Phase-only optimization
# ==========================================================

def phase_optimize(G,runs=12):

    def objective(theta):

        v = np.exp(1j*np.r_[0.,theta])

        return -float(
            np.vdot(v,G@v).real/d**2
        )

    best = None

    for j in range(runs):

        initial = (
            np.zeros(d-1)
            if j == 0
            else rng.uniform(-np.pi,np.pi,d-1)
        )

        opt = minimize(
            objective,
            initial,
            method="BFGS",
            options={
                "gtol":1e-9,
                "maxiter":200
            }
        )

        value = -float(opt.fun)

        if best is None or value > best[0]:

            best = (
                value,
                np.exp(1j*np.r_[0.,opt.x])
            )

    return best

# ==========================================================
# 8. Feasible rank-two recovery search
# ==========================================================
#
# Every row of V has unit norm.
# X = V V^H is therefore a feasible correlation
# matrix and defines an explicit CPTP recovery.
#
# This is a feasible search, not a global SDP solver.

def rank_two_optimize(G,phase_v,runs=8):

    def decode(p):

        p = p.reshape(d,3)

        eta = p[:,0]
        theta = p[:,1]
        phi = p[:,2]

        return np.column_stack([
            np.cos(eta)*np.exp(1j*theta),
            np.sin(eta)*np.exp(1j*phi)
        ])

    def objective(p):

        V = decode(p)

        return -float(
            np.trace(
                V.conj().T@G@V
            ).real/d**2
        )

    best_V = np.column_stack([
        phase_v,
        np.zeros(d,complex)
    ])

    best_value = float(
        np.trace(
            best_V.conj().T@G@best_V
        ).real/d**2
    )

    for _ in range(runs):

        initial = rng.uniform(
            -np.pi,np.pi,3*d
        )

        opt = minimize(
            objective,
            initial,
            method="BFGS",
            options={
                "gtol":1e-9,
                "maxiter":300
            }
        )

        V = decode(opt.x)
        value = -float(opt.fun)

        if value > best_value:

            best_value = value
            best_V = V

    assert np.max(
        abs(np.sum(abs(best_V)**2,axis=1)-1)
    ) < tol

    return best_value,best_V

# Select the most frustrated channels in each family.
# Preserve all survey records to avoid hiding selection.

selected = []

for family in families:

    subset = [
        (r,G) for r,G in candidates
        if r["family"] == family
    ]

    subset.sort(
        key=lambda item:item[0]["max_cycle_phase"],
        reverse=True
    )

    selected.extend(subset[:16])

selected.append((
    {
        "family":"exact_asymmetric_witness",
        "geometry":[0.1,0.25,0.15],
        "noise_parameters":[
            [0.,0.],momentum.tolist()
        ],
        "weights":[0.75,0.25],
        "max_cycle_phase":frustration(G_exact)
    },
    G_exact
))

print("\n===== RECOVERY ARCHITECTURE SEARCH =====")

comparisons = []
max_gap = 0.
best_candidate = None
max_bell_error = 0.

for record,G in selected:

    phase_value,v = phase_optimize(G)

    rank_value,V = rank_two_optimize(G,v)

    K = gram_kraus(G)
    A = recovery_kraus(V)

    assert completeness(K) < tol
    assert completeness(A) < tol

    observed = kraus_fidelity(A,K)
    independent = bell_fidelity(A,K)

    assert abs(observed-rank_value) < tol
    assert abs(independent-rank_value) < tol

    max_bell_error = max(
        max_bell_error,
        abs(independent-rank_value)
    )

    spectral = float(
        np.linalg.eigvalsh(G)[-1]/d
    )

    magnitude = float(
        np.abs(G).sum()/d**2
    )

    assert rank_value <= spectral+tol
    assert rank_value <= magnitude+tol

    gap = rank_value-phase_value

    comparison = {
        **record,
        "best_observed_phase_fidelity":
            phase_value,
        "feasible_rank_two_fidelity":
            rank_value,
        "observed_gap":gap,
        "spectral_bound":spectral,
        "magnitude_bound":magnitude,
        "rank_two_singular_values":
            np.linalg.svd(
                V,compute_uv=False
            ).tolist()
    }

    comparisons.append(comparison)

    if gap > max_gap:

        max_gap = gap

        best_candidate = {
            **comparison,
            "gram_real":G.real.tolist(),
            "gram_imag":G.imag.tolist(),
            "recovery_factor_real":
                V.real.tolist(),
            "recovery_factor_imag":
                V.imag.tolist()
        }

    if gap > 1e-7:

        print(
            "CANDIDATE:",
            record["family"],
            "gap:",gap,
            "geometry:",record["geometry"]
        )

# ==========================================================
# 9. Summary and certificate
# ==========================================================

frustrated_count = sum(
    r["max_cycle_phase"] > 1e-6
    for r in records
)

positive_gap_count = sum(
    r["observed_gap"] > 1e-7
    for r in comparisons
)

result = {
    "checkpoint":"AQS-008B",
    "previous_certificate_sha256":actual,
    "exact_cycle_product":"1/4 - 3*I/16",
    "exact_cycle_phase":
        float(np.angle(expected_product)),
    "stochastic_frustration_established":True,
    "survey_configurations":len(records),
    "frustrated_configurations":frustrated_count,
    "recovery_comparisons":len(comparisons),
    "positive_numerical_gap_candidates":
        positive_gap_count,
    "largest_observed_gap":max_gap,
    "best_candidate":best_candidate,
    "max_independent_bell_error":
        max_bell_error,
    "global_unitary_optima_certified":False,
    "global_rank_two_optima_certified":False,
    "physical_nonunitary_advantage_proven":False,
    "hardware_validation":False,
    "novelty_established":False,
    "records":records,
    "comparisons":comparisons,
    "runtime_seconds":time.perf_counter()-start
}

output = root/"results/AQS_008B_certificate.json"

output.write_text(json.dumps(result,indent=2))

print("\n===== VERIFICATION SUMMARY =====")
print("Stochastic channels:",len(records))
print("Frustrated channels:",frustrated_count)
print("Recovery comparisons:",len(comparisons))
print("Positive numerical gap candidates:",
      positive_gap_count)
print("Largest observed gap:",max_gap)
print("Maximum independent Bell error:",
      max_bell_error)

if best_candidate is not None:

    print("\n===== BEST CANDIDATE =====")

    for key in [
        "family",
        "geometry",
        "noise_parameters",
        "weights",
        "best_observed_phase_fidelity",
        "feasible_rank_two_fidelity",
        "observed_gap"
    ]:
        print(key,":",best_candidate[key])

print("\nCertificate:",output)
print("Runtime:",result["runtime_seconds"])
print("AQS-008B: PASS")
print("STOCHASTIC PHASE FRUSTRATION: ESTABLISHED")
print("GLOBAL NONUNITARY ADVANTAGE: NOT YET PROVEN")
print("NOVELTY ESTABLISHED: FALSE")
