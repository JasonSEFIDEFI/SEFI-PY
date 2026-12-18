"""
CP007: Independent forward/inverse timing errors.

Let T=pi+ef, S=pi+er, and m=S-T.

For each oscillator, define g=J/sqrt(2).

The forced-oscillator propagator is

 E_b(T) = exp(-i*T*(1/2-g_b^2))
          D(-g_b) R(T) D(g_b).

For vacuum input and common momentum kick,
the final residual coherent amplitude is

 z_b = g_b*(exp(i*m)-1)+i*p*exp(i*S).

Its pairwise distinguishability produces
the attenuation

 exp(-sin(m/2)^2*||n_b-n_c||^2/2).

The deterministic phase difference is

 (sin(m)-m)*(||g_b||^2-||g_c||^2).

The remaining kick-dependent phase depends
on S rather than T.

Thus the raw logical correlation matrix
is available in closed form even when S!=T.

The robustness bound uses

 |1-exp(-a)| <= a, a>=0,
 |exp(i*x)-1| <= |x|,

and the correlation-matrix perturbation
bound established in CP006.
"""

import csv,json
from pathlib import Path

import numpy as np
import sympy as s

from scipy.linalg import eigh
from scipy.optimize import brentq,minimize

ROOT = Path(__file__).resolve().parent

cert = json.loads(
    (ROOT.parent /
     "CP003-optimal-disturbance" /
     "certificate.json").read_text()
)

support = [
    (row["k"],float(s.sympify(row["weight"])))
    for row in cert["weights"]
    if s.sympify(row["weight"]) != 0
]

ks = np.asarray([k for k,_ in support],float)
w = np.asarray([w for _,w in support])

assert len(w) == 12
assert abs(w.sum()-1) < 1e-12
assert w.min() > 0

t = float(s.sympify(cert["t"]))

r = np.sqrt(2)

n = np.array([
    [0,0],[1,0],[0,1],[2,2]
],float)

J = .1+n/r
g = J/r

g2 = np.sum(g*g,axis=1)

B = np.array([
    [1,0],[0,1],[1/r,1/r],[1/r,1j/r]
])

P = B@np.linalg.solve(
    B.conj().T@B,B.conj().T
)

X = B@B.conj().T

G = np.eye(4)+t*(P-np.diag(P.diagonal()))

v = np.exp(1j*np.array([
    0,-np.pi/4,-np.pi/8,np.pi/8
]))

delta = 2-4*np.sqrt(1+1/r)/(2+1/r)

Fstar = .25+t/8
FU = Fstar-t*delta/16
gap = Fstar-FU

dn = n[:,None,:]-n[None,:,:]
dn2 = np.sum(dn**2,axis=2)

gd = g2[:,None]-g2[None,:]

# Exact generalized logical channel.

def channel(ef,er):

    mismatch = er-ef

    u = np.exp(
        1j*np.pi/4
        *np.cos(er/2)**2
        *(ks@n.T)
    )

    matched = np.einsum(
        "k,ki,kj->ij",w,u,u.conj()
    )

    damp = np.exp(
        -.5*np.sin(mismatch/2)**2*dn2
    )

    phase = np.exp(
        1j*(np.sin(mismatch)-mismatch)*gd
    )

    return phase*damp*matched

assert np.max(
    np.abs(channel(0,0)-G)
) < 1e-12

# Analytical robustness coefficients.

H = 1+np.abs(X)
np.fill_diagonal(H,0)

kd = np.einsum(
    "ki,bci->kbc",ks,dn
)

Lt = (
    (np.pi/4)
    *np.einsum("k,bc,kbc->",w,H,np.abs(kd))
    /16
)

Lm = np.sum(H*dn2)/32
Lp = np.sum(H*np.abs(gd))/16

def lower(ef,er):

    m = er-ef

    return (
        gap
        -Lt*np.sin(er/2)**2
        -Lm*np.sin(m/2)**2
        -Lp*abs(np.sin(m)-m)
    )

def box_lower(eps):

    assert 0 <= eps <= np.pi/2

    return (
        gap
        -Lt*np.sin(eps/2)**2
        -Lm*np.sin(eps)**2
        -Lp*(2*eps-np.sin(2*eps))
    )

limits = {
    "forward_only":
        brentq(lambda e:lower(e,0),0,.5),
    "inverse_only":
        brentq(lambda e:lower(0,e),0,.5),
    "matched":
        brentq(lambda e:lower(e,e),0,.5),
    "simultaneous_box":
        brentq(box_lower,0,.5)
}

eps = .8*limits["simultaneous_box"]

assert box_lower(eps) > 0

# Direct oscillator evolution: no use of
# the analytical coherent-state identity.

def direct(N,ef,er):

    T = np.pi+ef
    S = np.pi+er

    a = np.diag(np.sqrt(np.arange(1,N)),1)

    Q = (a+a.T)/r
    H0 = np.diag(np.arange(N)+.5)

    Qe,QV = eigh(Q)

    vac = np.eye(N,dtype=complex)[:,0]

    grams = []

    for j in range(2):

        res = []

        Kphase = np.exp(
            -1j*r*np.pi/8
            *np.outer(Qe,ks[:,j])
        )

        for b in range(4):

            e,V = eigh(H0+J[b,j]*Q)

            Eforward = (
                V*np.exp(-1j*T*e)
            )@V.conj().T

            Einverse = (
                V*np.exp(1j*S*e)
            )@V.conj().T

            pre = QV.conj().T@Eforward@vac

            states = (
                Einverse@QV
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
        "k,kbc,kbc->bc",w,grams[0],grams[1]
    )

cases = [
    (0,0),
    (.12,-.07),
    (-.13,.19),
    (eps,-eps),
    (-eps,eps),
    (eps,eps)
]

direct_errors = []

for ef,er in cases:

    error = float(np.max(np.abs(
        direct(64,ef,er)-channel(ef,er)
    )))

    print("direct",ef,er,error,flush=True)

    assert error < 1e-10

    direct_errors.append(error)

# Sample the simultaneous error region,
# including all four box corners.

rng = np.random.default_rng(20261218)

rows = []

samples = np.vstack([
    rng.uniform(-eps,eps,(64,2)),
    np.array([
        (eps,eps),(eps,-eps),
        (-eps,eps),(-eps,-eps)
    ])
])

for ef,er in samples:

    M = channel(ef,er)

    FC = (np.trace(M@X)/16).real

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

    empirical = FC-best

    Lchannel = gap-np.sum(H*np.abs(M-G))/16

    Lbound = lower(ef,er)

    assert np.linalg.eigvalsh(M).min() > -1e-12

    assert Lchannel >= Lbound-1e-12

    assert Lbound >= box_lower(eps)-1e-12

    assert empirical >= Lchannel-1e-12

    rows.append([
        ef,er,Lbound,Lchannel,
        FC,best,empirical
    ])

with (ROOT/"timing_samples.csv").open(
    "w",newline=""
) as f:

    wr = csv.writer(f)

    wr.writerow([
        "forward_error","inverse_error",
        "analytic_lower","channel_lower",
        "fixed_CPTP","unitary_candidate",
        "sampled_witness_gap"
    ])

    wr.writerows(rows)

report = {
    "scope": (
        "independent forward/inverse pulse durations; "
        "fixed ideal recovery, no phase recalibration"
    ),
    "baseline_gap": float(gap),
    "loss_coefficients": {
        "inverse_time_sin_squared": float(Lt),
        "mismatch_sin_squared": float(Lm),
        "deterministic_phase": float(Lp)
    },
    "sufficient_timing_thresholds_rad": {
        k:float(v) for k,v in limits.items()
    },
    "tested_simultaneous_box_rad": float(eps),
    "box_guaranteed_gap": float(box_lower(eps)),
    "sample_count": len(rows),
    "min_sampled_witness_gap":
        float(min(row[-1] for row in rows)),
    "max_direct_oscillator_error":
        max(direct_errors),
    "note": (
        "Timing thresholds are sufficient, "
        "not failure points. Numerical optimizer "
        "provides attained unitary values only."
    )
}

(ROOT/"verification.json").write_text(
    json.dumps(report,indent=2)+"\n"
)

print(json.dumps(report,indent=2))

print(
    "PASS: independent timing model "
    "and analytical robustness certificate."
)
