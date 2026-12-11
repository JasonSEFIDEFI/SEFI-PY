import hashlib
import json
import time
from pathlib import Path

import numpy as np
import sympy as sp

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from scipy.optimize import minimize

start = time.perf_counter()
root = Path.home() / "Research/AQS-Research"
tol = 1e-10
rng = np.random.default_rng(20261211)

print("=" * 70)
print("AQS-007: CERTIFIED QUANTITATIVE RECOVERY SEPARATION")
print("=" * 70)

# 1. Provenance

previous = root / "results/AQS_006_certificate.json"

expected = (
    "c428001026f0be3befe2873cf74bafe52"
    "334dd2454799300f18bebd9fc803326"
)

actual = hashlib.sha256(
    previous.read_bytes()
).hexdigest()

assert actual == expected

print("AQS-006 provenance: PASS")

# 2. Exact continuous channel family

d = 4
t = sp.symbols("t", real=True)
I = sp.I
s = sp.sqrt(2)

B = sp.Matrix([
    [1, 0],
    [0, 1],
    [1/s, 1/s],
    [1/s, I/s]
])

def simp(M):
    return M.applyfunc(sp.simplify)

X = simp(B * B.H)
P = simp(B * (B.H*B).inv() * B.H)

Id = sp.eye(d)
Dp = sp.diag(*[P[i,i] for i in range(d)])

assert simp(P*P-P) == sp.zeros(d)
assert simp(P.H-P) == sp.zeros(d)
assert simp(P*X-X) == sp.zeros(d)

G = simp(Id+t*(P-Dp))
Y = simp(Id+t*(Id-Dp))
S = simp(Y-G)

assert simp(S-t*(Id-P)) == sp.zeros(d)
assert simp(S*X) == sp.zeros(d)

for i in range(d):
    assert G[i,i] == 1
    assert P[i,i].is_nonnegative
    assert (1-P[i,i]).is_nonnegative

primal = sp.simplify(sp.trace(G*X)/16)
dual = sp.simplify(sp.trace(Y)/16)

assert primal == dual
assert sp.simplify(primal-(2+t)/8) == 0

print("\n===== EXACT PARAMETRIC FAMILY =====")
print("Primal optimum:", primal)
print("Dual optimum:", dual)
print("Complementary slackness: PASS")
print("PSD certificate: G >= (1-t) I")
print("Parameter domain: 0 <= t <= 1")

# 3. Exact geometric distance obstruction

eps = sp.Rational(1,10)
delta = 2*eps+eps**2

lower = (1-delta)**2
upper = 8*delta**2

contradiction = sp.simplify(lower-upper)

assert delta < 1
assert contradiction > 0

# The contradiction excludes every unit-modulus
# vector with distance <= 1/10 from range(B).

distance_squared_bound = eps**2
gap_bound = t*distance_squared_bound/16

assert sp.simplify(gap_bound-t/1600) == 0

print("\n===== EXACT DISTANCE CERTIFICATE =====")
print("Maximum assumed distance:", eps)
print("Squared-modulus error bound:", delta)
print("Lower cross-term bound:", lower)
print("Upper cross-term bound:", upper)
print("Contradiction margin:", contradiction)
print("Distance squared strictly greater than:",
      distance_squared_bound)
print("Certified fidelity gap greater than:", gap_bound)

# 4. Verify cross-term identities independently

ar, ai, br, bi = sp.symbols(
    "ar ai br bi", real=True
)

a = ar+I*ai
b = br+I*bi

def abs2(z):
    return sp.expand(z*sp.conjugate(z))

w = B*sp.Matrix([a,b])

mean = (abs2(a)+abs2(b))/2
real_cross = ar*br+ai*bi
imag_cross = ar*bi-ai*br

assert sp.expand(
    abs2(w[2])-mean-real_cross
) == 0

assert sp.expand(
    abs2(w[3])-mean+imag_cross
) == 0

assert sp.expand(
    real_cross**2+imag_cross**2
    -abs2(a)*abs2(b)
) == 0

print("Cross-term identities: PASS")

# 5. Numerical comparison of the entire family

Pn = np.array(P.evalf(), dtype=complex)
Bn = np.array(B.evalf(), dtype=complex)
Qn = np.eye(d)-Pn

H = Pn-np.diag(np.diag(Pn))

A = [
    np.diag(Bn[:,j].conj())
    for j in range(2)
]

assert np.linalg.norm(
    sum(a.conj().T@a for a in A)-np.eye(d)
) < tol

def phase_vector(theta):
    return np.exp(1j*np.r_[0.0,theta])

def distance2(theta):
    v = phase_vector(theta)
    return float(np.vdot(v,Qn@v).real)

# The same phase optimizer applies to every t>0.

candidates = []

for _ in range(512):

    initial = rng.uniform(-np.pi,np.pi,3)

    opt = minimize(
        distance2,
        initial,
        method="BFGS",
        options={"gtol":1e-10,"maxiter":300}
    )

    candidates.append(
        (float(opt.fun),opt.x)
    )

best_distance, best_theta = min(
    candidates,key=lambda x:x[0]
)

v = phase_vector(best_theta)

assert best_distance > float(eps**2)

print("\n===== NUMERICAL GEOMETRIC OPTIMIZATION =====")
print("Optimization runs:", len(candidates))
print("Best observed squared distance:", best_distance)
print("Certified squared-distance lower bound:",
      float(eps**2))

records = []
max_identity_error = 0.0
max_kraus_error = 0.0
max_fidelity_error = 0.0
max_bell_error = 0.0

bell = np.eye(d,dtype=complex).reshape(-1)/np.sqrt(d)

for tau in np.linspace(0,1,201):

    Gn = np.eye(d)+tau*H

    vals,vecs = np.linalg.eigh(Gn)

    assert vals.min() >= 1-tau-tol

    K = [
        np.diag(np.sqrt(max(lam,0))*vecs[:,j])
        for j,lam in enumerate(vals)
    ]

    completeness = np.linalg.norm(
        sum(k.conj().T@k for k in K)-np.eye(d)
    )

    max_kraus_error = max(
        max_kraus_error,completeness
    )

    assert completeness < tol

    composed = [a@k for a in A for k in K]

    observed = sum(
        abs(np.trace(k))**2 for k in composed
    )/16

    exact = (2+tau)/8

    err = abs(observed-exact)
    max_fidelity_error = max(max_fidelity_error,err)
    assert err < tol

    bell_fidelity = sum(
        abs(np.vdot(
            bell,np.kron(np.eye(d),k)@bell
        ))**2
        for k in composed
    )

    err = abs(bell_fidelity-exact)
    max_bell_error = max(max_bell_error,err)
    assert err < tol

    phase = float(np.vdot(v,Gn@v).real/16)
    identity = float(Gn.sum().real/16)

    observed_gap = exact-phase
    geometric_gap = tau*best_distance/16

    err = abs(observed_gap-geometric_gap)

    max_identity_error = max(
        max_identity_error,err
    )

    assert err < tol

    certified_gap = tau/1600

    if tau > 0:
        assert observed_gap > certified_gap

    records.append({
        "t":float(tau),
        "identity_fidelity":identity,
        "best_observed_unitary_fidelity":phase,
        "exact_cptp_fidelity":float(exact),
        "certified_unitary_upper_bound":
            float(exact-certified_gap),
        "observed_gap":float(observed_gap),
        "certified_gap_lower_bound":
            float(certified_gap)
    })

# 6. Publication figures

ts = np.array([r["t"] for r in records])
cptp = np.array([
    r["exact_cptp_fidelity"] for r in records
])
unitary = np.array([
    r["best_observed_unitary_fidelity"]
    for r in records
])
identity = np.array([
    r["identity_fidelity"] for r in records
])
certified = np.array([
    r["certified_unitary_upper_bound"]
    for r in records
])

plt.rcParams.update({
    "font.size":10,
    "axes.spines.top":False,
    "axes.spines.right":False,
    "pdf.fonttype":42
})

fig,ax = plt.subplots(figsize=(6.5,4.2))

ax.plot(ts,cptp,label="Exact optimal CPTP",lw=2)
ax.plot(ts,certified,"--",
        label="Certified unitary upper bound")
ax.plot(ts,unitary,
        label="Best numerical unitary")
ax.plot(ts,identity,":",
        label="Identity recovery")

ax.set_xlabel("Channel parameter t")
ax.set_ylabel("Entanglement fidelity")
ax.legend(frameon=False,fontsize=8)
fig.tight_layout()

for ext in ["pdf","svg","png"]:
    fig.savefig(
        root/f"figures/AQS_007_recovery_family.{ext}",
        dpi=300,bbox_inches="tight"
    )

plt.close(fig)

fig,ax = plt.subplots(figsize=(6.5,4.2))

ax.plot(
    ts,100*(cptp-unitary),
    label="Observed separation",lw=2
)

ax.plot(
    ts,100*ts/1600,"--",
    label="Certified lower bound",lw=2
)

ax.set_xlabel("Channel parameter t")
ax.set_ylabel("Fidelity gap (percentage points)")
ax.legend(frameon=False)
fig.tight_layout()

for ext in ["pdf","svg","png"]:
    fig.savefig(
        root/f"figures/AQS_007_certified_gap.{ext}",
        dpi=300,bbox_inches="tight"
    )

plt.close(fig)

# 7. Certificate

result = {
    "checkpoint":"AQS-007",
    "previous_certificate_sha256":actual,
    "parameter_domain":"0 <= t <= 1",
    "exact_optimum":str(primal),
    "distance_squared_strict_lower_bound":"1/100",
    "exact_gap_strict_lower_bound":"t/1600 for t>0",
    "contradiction_margin":str(contradiction),
    "exact_primal_dual_equality":True,
    "optimization_runs":len(candidates),
    "best_observed_distance_squared":best_distance,
    "channel_configurations":len(records),
    "max_geometric_identity_error":max_identity_error,
    "max_kraus_error":max_kraus_error,
    "max_fidelity_error":max_fidelity_error,
    "max_bell_error":max_bell_error,
    "physical_saddle_realization":False,
    "hardware_validation":False,
    "novelty_established":False,
    "records":records,
    "runtime_seconds":time.perf_counter()-start
}

output = root/"results/AQS_007_certificate.json"

output.write_text(json.dumps(result,indent=2))

print("\n===== VERIFICATION SUMMARY =====")
print("Physical channel configurations:",len(records))
print("Maximum geometric identity error:",max_identity_error)
print("Maximum Kraus error:",max_kraus_error)
print("Maximum fidelity error:",max_fidelity_error)
print("Maximum Bell fidelity error:",max_bell_error)

for tau in [0.5,1.0]:
    print("\nParameter:",tau)
    print("Exact CPTP optimum:",(2+tau)/8)
    print("Observed fidelity gap:",tau*best_distance/16)
    print("Certified strict gap bound:",tau/1600)

print("\nCertificate:",output)
print("Figures:",root/"figures")
print("Runtime:",result["runtime_seconds"])
print("AQS-007: PASS")
print("QUANTITATIVE SEPARATION CERTIFIED")
print("NOVELTY ESTABLISHED: FALSE")
