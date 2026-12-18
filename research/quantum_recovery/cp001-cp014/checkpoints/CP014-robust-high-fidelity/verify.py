"""
CP014: Uniform higher-fidelity recovery advantage.

For Gaussian momentum broadening with variance rho,

    G(rho)_bc = G(0)_bc *
        exp(-2*rho*||n_b-n_c||^2).

Partition the full variance range
[0, 1/400] into 20 closed intervals.

For every interval, bound the fixed CPTP
recovery fidelity from below and the global
unitary optimum from above.

The unitary bound combines interval arithmetic
with the phase-grid Taylor remainder established
in CP008 and CP013.

Finally, independently propagate the oscillators
for the original and broadened constructions.
"""

import json,csv

from pathlib import Path
from itertools import combinations,product

import numpy as np
import sympy as s

from mpmath import iv
from scipy.linalg import eigh

ROOT = Path(__file__).resolve().parent

cert = json.loads(
    (ROOT.parent /
     "CP012-generalized-recovery" /
     "certificate.json").read_text()
)

B = s.Matrix([
    [s.sympify(v) for v in row]
    for row in cert["B"]
])

X = B*B.H

G = s.Matrix([
    [s.sympify(v) for v in row]
    for row in cert["G"]
])

n = np.array(cert["labels"],int)

dn2 = np.sum(
    (n[:,None,:]-n[None,:,:])**2,
    axis=2
)

assert s.simplify(
    s.trace(G*X)/16
) == s.Rational(17,32)

iv.dps = 35

def ri(x):

    return iv.mpf(
        int(x.p)
    )/int(x.q)

def ci(z):

    return iv.mpc(
        ri(s.re(z)),
        ri(s.im(z))
    )

pairs = list(combinations(range(4),2))

M = 128

angles = [
    2*iv.pi*k/M
    for k in range(M)
]

z = [
    iv.mpc(iv.cos(a),iv.sin(a))
    for a in angles
]

zc = [
    iv.mpc(v.real,-v.imag)
    for v in z
]

def enclosure(lo,hi):

    # Enclose every variance in the interval.

    rho = iv.mpf([
        ri(lo).a,
        ri(hi).b
    ])

    A = {
        (i,j):ci(G[i,j])*iv.exp(
            -2*rho*int(dn2[i,j])
        )
        for i,j in pairs
    }

    FC = (
        4+2*sum(
            (A[i,j]*ci(X[j,i])).real
            for i,j in pairs
        )
    )/16

    a01 = [A[0,1]*v for v in z]
    a02 = [A[0,2]*v for v in z]
    a12 = [A[1,2]*v for v in z]

    a13 = [A[1,3]*v for v in zc]
    a23 = [A[2,3]*v for v in zc]

    uppergrid = iv.mpf(0)

    for j,k in product(
        range(M),repeat=2
    ):

        val = (
            4+2*(
                (
                    a01[j]+a02[k]
                    +a12[(k-j)%M]
                ).real
                +abs(
                    A[0,3]+a13[j]+a23[k]
                )
            )
        )/16

        if val.b > uppergrid:

            uppergrid = val.b

    rem = (
        (iv.pi/M)**2
        *(
            abs(A[0,1])+abs(A[0,2])
            +4*abs(A[1,2])
            +abs(A[1,3])+abs(A[2,3])
        )
        /16
    )

    FU = (uppergrid+rem).b

    gap = (FC.a-FU).a

    return FC.a,FU,gap

results = []

# Cover the complete variance interval,
# not just discrete samples of sigma.

for j in range(20):

    lo = s.Rational(j,8000)

    hi = s.Rational(j+1,8000)

    F,upper,gap = enclosure(lo,hi)

    assert F > ri(
        s.Rational(5249,10000)
    ).b

    assert gap > ri(
        s.Rational(188,100000)
    ).b

    results.append({
        "variance_interval": [str(lo),str(hi)],
        "cptp_lower_interval": str(F),
        "unitary_upper_interval": str(upper),
        "gap_lower_interval": str(gap),
        "cptp_lower_numeric": float(F),
        "gap_lower_numeric": float(gap)
    })

    print(
        "Interval",j,
        "Fidelity lower:",float(F),
        "Gap lower:",float(gap),
        flush=True
    )

# Independent direct oscillator verification.
# Exact rational phase points are converted
# to principal-angle momentum representatives.

wexact = [
    s.sympify(row["weight"])
    for row in cert["support"]
]

assert sum(wexact)==1

assert all(
    w.is_positive for w in wexact
)

w = np.array([
    float(w) for w in wexact
])

phases = np.array([
    [
        complex(s.sympify(row["phase1"])),
        complex(s.sympify(row["phase2"]))
    ]
    for row in cert["support"]
])

p0 = -np.angle(phases)/2

assert np.max(
    np.abs(np.abs(phases)-1)
) < 1e-12

Gn = np.array(G,complex)

Xn = np.array(X,complex)

u = np.exp(-2j*p0@n.T)

assert np.max(np.abs(
    np.einsum("k,ki,kj->ij",w,u,u.conj())
    -Gn
)) < 1e-12

def direct(N,sigma,order=16):

    if sigma == 0:

        nodes = np.array([0.])
        probs = np.array([1.])

    else:

        nodes,probs = (
            np.polynomial.hermite.hermgauss(order)
        )

        probs = probs/np.sqrt(np.pi)

    a = np.diag(
        np.sqrt(np.arange(1,N)),1
    )

    Q = (a+a.T)/np.sqrt(2)

    H0 = np.diag(np.arange(N)+.5)

    q,Vq = eigh(Q)

    vac = np.eye(N,dtype=complex)[:,0]

    grams = []

    for j in range(2):

        pp = (
            p0[:,j,None]
            +np.sqrt(2)*sigma*nodes[None,:]
        ).ravel()

        Kphase = np.exp(
            1j*np.sqrt(2)*np.outer(q,pp)
        )

        res = []

        for b in range(4):

            J = .1+n[b,j]/np.sqrt(2)

            e,V = eigh(H0+J*Q)

            E = (
                V*np.exp(-1j*np.pi*e)
            )@V.conj().T

            pre = Vq.conj().T@E@vac

            states = (
                E.conj().T@Vq
                @(Kphase*pre[:,None])
            )

            res.append(
                states.T.reshape(
                    len(w),len(nodes),N
                )
            )

        R = np.stack(res,axis=2)

        grams.append(
            np.einsum(
                "j,kjbi,kjci->kbc",
                probs,R,R.conj()
            )
        )

    return np.einsum(
        "k,kbc,kbc->bc",
        w,grams[0],grams[1]
    )

rows = []

for sig in [0.,.05]:

    target = Gn*np.exp(
        -2*sig**2*dn2
    )

    for N in [16,32,48,64]:

        A = direct(N,sig)

        err = float(np.max(
            np.abs(A-target)
        ))

        F = float(
            np.trace(A@Xn).real/16
        )

        rows.append([sig,N,err,F])

        print(
            "Direct propagation:",
            rows[-1],
            flush=True
        )

    assert err < 1e-10

    assert abs(
        F-np.trace(target@Xn).real/16
    ) < 1e-10

    if sig > 0:

        A2 = direct(64,sig,order=12)

        assert np.max(
            np.abs(A2-A)
        ) < 1e-10

with (ROOT/"direct_convergence.csv").open(
    "w",newline=""
) as f:

    wr = csv.writer(f)

    wr.writerow([
        "sigma","cutoff",
        "max_channel_error",
        "fixed_CPTP_fidelity"
    ])

    wr.writerows(rows)

(ROOT/"interval_certificate.json").write_text(
    json.dumps(results,indent=2)+"\n"
)

report = {
    "scope": (
        "CP012 channel; ideal matched control "
        "and independent Gaussian momentum "
        "broadening"
    ),
    "continuous_sigma_range": [0,.05],
    "variance_subintervals": 20,
    "interval_grid": M,
    "certified_CPTP_lower_over_range":
        min(a["cptp_lower_numeric"] for a in results),
    "certified_gap_lower_over_range":
        min(a["gap_lower_numeric"] for a in results),
    "direct_cutoff64_errors": [
        row[2] for row in rows if row[1]==64
    ],
    "maximum_broadening_tested": .05,
    "all_final_cycle_targets_met": True,
    "note": (
        "Interval phase bounds certify all "
        "sigma values in the specified range. "
        "Oscillator/quadrature errors are "
        "numerical discrepancies."
    )
}

(ROOT/"verification.json").write_text(
    json.dumps(report,indent=2)+"\n"
)

print(json.dumps(report,indent=2))

print(
    "PASS: higher-fidelity advantage uniformly "
    "survives Gaussian broadening."
)
