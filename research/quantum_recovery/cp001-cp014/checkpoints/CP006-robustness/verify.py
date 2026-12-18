from pathlib import Path
import json,csv

import numpy as np
import sympy as s

from scipy.linalg import eigh
from scipy.optimize import minimize

ROOT = Path(__file__).resolve().parent

cert = json.loads(
    (ROOT.parent /
     "CP003-optimal-disturbance" /
     "certificate.json").read_text()
)

ks = np.array([
    z["k"] for z in cert["weights"]
],float)

w = np.array([
    float(s.sympify(z["weight"]))
    for z in cert["weights"]
])

assert len(w) == 64
assert np.count_nonzero(w) == 12
assert np.min(w) >= 0
assert abs(w.sum()-1) < 1e-12

t = float(s.sympify(cert["t"]))

n = np.array([
    [0,0],[1,0],[0,1],[2,2]
],float)

r = np.sqrt(2)

B = np.array([
    [1,0],[0,1],[1/r,1/r],[1/r,1j/r]
])

X = B@B.conj().T

P = B@np.linalg.solve(
    B.conj().T@B,B.conj().T
)

G = np.eye(4)+t*(P-np.diag(P.diagonal()))

delta = 2-4*np.sqrt(1+1/r)/(2+1/r)

Fstar = .25+t/8
FU = Fstar-t*delta/16
gap = Fstar-FU

v = np.exp(1j*np.array([
    0,-np.pi/4,-np.pi/8,np.pi/8
]))

# ROBUSTNESS CERTIFICATE
#
# For valid perturbed correlation matrix M,
# the fixed CPTP witness minus the best
# unitary fidelity is bounded below by
#
# gap - sum((1+abs(X_bc))*abs(M-G)_bc)/16.
#
# The diagonal entries do not change.

H = 1+np.abs(X)
np.fill_diagonal(H,0)

dn = n[:,None,:]-n[None,:,:]

kd = np.einsum(
    "ki,bci->kbc",ks,dn
)

# Probability perturbations:
# every unitary fidelity is in [0,1].
# The fixed CPTP fidelity is bounded above
# by lambda_max(X)/4.

Lw = 1+(2+1/r)/4

Ln = (
    (np.pi/4)*2
    *(w@np.abs(ks).sum(axis=1))
    *H.sum()/16
)

Lk = (
    (np.pi/4)
    *np.sum(H*np.abs(dn).sum(axis=2))
    /16
)

Lcross = (
    (np.pi/4)*4*H.sum()/16
)

Lt = (
    (np.pi/4)
    *np.einsum("k,bc,kbc->",w,H,np.abs(kd))
    /16
)

# Exact phase channel at a common duration
# T=pi+tau, followed by its exact inverse.

def channel(ww,nn,kk,tau):

    u = np.exp(
        1j*np.pi/4
        *np.cos(tau/2)**2
        *(kk@nn.T)
    )

    return np.einsum(
        "k,ki,kj->ij",ww,u,u.conj()
    )

assert np.max(
    np.abs(channel(w,n,ks,0)-G)
) < 1e-12

def guaranteed(tv,eta,kappa,tau):

    return (
        gap
        -Lw*tv
        -Ln*eta
        -Lk*kappa
        -Lcross*eta*kappa
        -Lt*np.sin(tau/2)**2
    )

limits = {
    "probability_total_variation": gap/Lw,
    "force_label_absolute": gap/Ln,
    "kick_index_absolute": gap/Lk,
    "matched_timing_radians":
        2*np.arcsin(np.sqrt(gap/Lt))
}

print(
    "Individual sufficient thresholds:",
    json.dumps(limits,indent=2)
)

# Simultaneous error budgets.
# Allocate 10% of the baseline loss
# allowance to each principal error source.

budgets = (
    .1*limits["probability_total_variation"],
    .1*limits["force_label_absolute"],
    .1*limits["kick_index_absolute"],
    2*np.arcsin(np.sqrt(.1*gap/Lt))
)

assert guaranteed(*budgets) > 0

rng = np.random.default_rng(20261218)

rows = []
worst = None

for run in range(64):

    tvmax,eta,kappa,tau_max = budgets

    w1 = (
        (1-tvmax)*w
        +tvmax*rng.dirichlet(np.ones(64))
    )

    n1 = n+rng.uniform(-eta,eta,n.shape)

    k1 = ks+rng.uniform(-kappa,kappa,ks.shape)

    tau = rng.uniform(-tau_max,tau_max)

    tv = .5*np.abs(w1-w).sum()

    M = channel(w1,n1,k1,tau)
    Mgeo = channel(w,n1,k1,tau)

    geo_actual = (
        np.sum(H*np.abs(Mgeo-G))/16
    )

    geo_budget = (
        Ln*eta
        +Lk*kappa
        +Lcross*eta*kappa
        +Lt*np.sin(tau/2)**2
    )

    assert geo_actual <= geo_budget+1e-12

    assert np.linalg.eigvalsh(M).min() > -1e-12

    FC = np.trace(M@X).real/16

    def obj(z):

        u = np.exp(1j*np.r_[0,z])

        return -(u.conj()@M@u).real/16

    starts = np.vstack([
        np.angle(v[1:]),
        rng.uniform(-np.pi,np.pi,(2,3))
    ])

    best = -min(
        minimize(obj,z,method="BFGS").fun
        for z in starts
    )

    lower = guaranteed(tv,eta,kappa,tau)

    observed = FC-best

    assert lower > 0
    assert observed >= lower-1e-12

    rows.append([
        run,tv,tau,lower,FC,best,observed
    ])

    if worst is None or observed < worst[0]:

        worst = (
            observed,w1,n1,k1,tau,M
        )

# Independently propagate truncated
# oscillators for the worst sampled case.

def direct(N,ww,nn,kk,tau):

    d = np.diag(
        np.sqrt(np.arange(1,N)),1
    )

    Q = (d+d.T)/np.sqrt(2)

    H0 = np.diag(np.arange(N)+.5)

    Qe,QV = eigh(Q)

    T = np.pi+tau

    vac = np.eye(N,dtype=complex)[:,0]

    grams = []

    for j in range(2):

        res = []

        Kphase = np.exp(
            -1j*np.sqrt(2)*np.pi/8
            *np.outer(Qe,kk[:,j])
        )

        for b in range(4):

            Evalues,V = eigh(
                H0+(.1+nn[b,j]/r)*Q
            )

            E = (
                V*np.exp(-1j*T*Evalues)
            )@V.conj().T

            pre = QV.conj().T@E@vac

            states = (
                E.conj().T@QV
                @(Kphase*pre[:,None])
            )

            res.append(states.T)

        R = np.stack(res,axis=1)

        grams.append(
            np.einsum(
                "kbi,kci->kbc",R,R.conj()
            )
        )

    return np.einsum(
        "k,kbc,kbc->bc",
        ww,grams[0],grams[1]
    )

_,w1,n1,k1,tau,M = worst

err = float(np.max(np.abs(
    direct(64,w1,n1,k1,tau)-M
)))

assert err < 1e-10

with (ROOT/"sampled_robustness.csv").open(
    "w",newline=""
) as f:

    writer = csv.writer(f)

    writer.writerow([
        "trial","TV","timing_error",
        "analytic_lower_bound",
        "fixed_CPTP_fidelity",
        "unitary_candidate","witness_gap"
    ])

    writer.writerows(rows)

report = {
    "scope": (
        "valid Schur channels; common timing "
        "shift with exact matched inverse"
    ),
    "baseline_gap": float(gap),
    "loss_coefficients": {
        "TV": float(Lw),
        "force": float(Ln),
        "kick": float(Lk),
        "cross": float(Lcross),
        "timing_sin_squared": float(Lt)
    },
    "one_at_a_time_sufficient_thresholds": {
        k:float(v) for k,v in limits.items()
    },
    "simultaneous_budgets": dict(zip(
        ["TV","force","kick","timing"],
        map(float,budgets)
    )),
    "worst_case_guaranteed_gap_at_simultaneous_budgets":
        float(guaranteed(*budgets)),
    "sample_count": len(rows),
    "min_sampled_witness_gap":
        float(min(row[-1] for row in rows)),
    "direct_oscillator_error_at_worst_sample": err,
    "note": (
        "Numerical unitary searches are candidate "
        "values; analytical guarantee uses the "
        "CP004 proof, not the searches."
    )
}

(ROOT/"verification.json").write_text(
    json.dumps(report,indent=2)+"\n"
)

print(json.dumps(report,indent=2))

print(
    "PASS: analytical robustness margin "
    "and perturbed oscillator cross-check."
)
