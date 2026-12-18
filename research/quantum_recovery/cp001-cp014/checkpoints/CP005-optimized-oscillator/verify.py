import csv, json, platform
from pathlib import Path

import numpy as np
import scipy
import sympy as s

from scipy.linalg import eigh, expm
from scipy.optimize import minimize

ROOT = Path(__file__).resolve().parent

cert = json.loads(
    (ROOT.parent /
     "CP003-optimal-disturbance" /
     "certificate.json").read_text()
)

weights = [
    (tuple(row["k"]), s.sympify(row["weight"]))
    for row in cert["weights"]
]

assert len(weights) == 64
assert len({k for k,_ in weights}) == 64

assert s.simplify(
    sum(w for _,w in weights)-1
) == 0

assert all(
    w.is_nonnegative is True
    for _,w in weights
)

support = [
    (k,float(w))
    for k,w in weights
    if w != 0
]

assert len(support) == 12

t = float(s.sympify(cert["t"]))

assert s.simplify(
    s.sympify(cert["t"])
    -(206+50*s.sqrt(2))/191
) == 0

B = np.array([
    [1,0],
    [0,1],
    [1/np.sqrt(2),1/np.sqrt(2)],
    [1/np.sqrt(2),1j/np.sqrt(2)]
],complex)

P = B@np.linalg.solve(B.conj().T@B,B.conj().T)
X = B@B.conj().T

G = np.eye(4)+t*(P-np.diag(P.diagonal()))

n = np.array([
    [0,0],[1,0],[0,1],[2,2]
])

v = np.exp(1j*np.array([
    0,-np.pi/4,-np.pi/8,np.pi/8
]))

delta = (
    2-4*np.sqrt(1+1/np.sqrt(2))
    /(2+1/np.sqrt(2))
)

Fstar = .25+t/8
FU = Fstar-t*delta/16
gap = Fstar-FU

# Direct propagation without using the
# analytical Weyl displacement identity.

def direct(N,method):

    a = np.diag(np.sqrt(np.arange(1,N)),1)
    Q = (a+a.T)/np.sqrt(2)
    H0 = np.diag(np.arange(N)+.5)

    vac = np.eye(N,dtype=complex)[:,0]

    def prop(H,angle):

        if method == "expm":
            return expm(1j*angle*H)

        e,W = eigh(H)

        return (
            W*np.exp(1j*angle*e)
        )@W.conj().T

    E = {
        j:prop(
            H0+(.1+j/np.sqrt(2))*Q,
            -np.pi
        )
        for j in [0,1,2]
    }

    used_k = sorted({
        k for pair,_ in support
        for k in pair
    })

    kicks = {
        k:prop(
            Q,-np.sqrt(2)*np.pi*k/8
        )
        for k in used_k
    }

    R = {
        (j,k):E[j].conj().T@kicks[k]@E[j]@vac
        for j in E
        for k in used_k
    }

    result = np.zeros((4,4),complex)

    for (k1,k2),w in support:

        A = np.stack([
            R[j,k1] for j in n[:,0]
        ])

        C = np.stack([
            R[j,k2] for j in n[:,1]
        ])

        result += (
            w
            *(A@A.conj().T)
            *(C@C.conj().T)
        )

    return result

rows = []

for N in [8,16,24,32,48,64]:

    M = direct(N,"eigh")

    err = float(np.max(np.abs(M-G)))

    FC = float(np.trace(M@X).real/16)

    FV = float(
        (v.conj()@M@v).real/16
    )

    rows.append([
        N,err,FC,FV,FC-FV,
        float(np.min(np.linalg.eigvalsh(M))),
        float(np.max(np.abs(np.diag(M)-1)))
    ])

    print(rows[-1],flush=True)

# Independent cross-check using expm.

M2 = direct(64,"expm")
cross = float(np.max(np.abs(M-M2)))

assert rows[-1][1] < 1e-11
assert cross < 1e-11

assert abs(rows[-1][2]-Fstar) < 1e-11
assert abs(rows[-1][3]-FU) < 1e-11

assert rows[-1][5] > -1e-11
assert rows[-1][6] < 1e-11

# Independent numerical search for the
# best diagonal unitary.

rng = np.random.default_rng(20261218)

def objective(z):

    q = np.exp(1j*np.r_[0,z])

    return -(q.conj()@M@q).real/16

starts = np.vstack([
    np.angle(v[1:]),
    rng.uniform(-np.pi,np.pi,(32,3))
])

best = -min(
    minimize(objective,z,method="BFGS").fun
    for z in starts
)

assert abs(best-FU) < 1e-9

with (ROOT/"convergence.csv").open(
    "w",newline=""
) as f:

    wr = csv.writer(f)

    wr.writerow([
        "cutoff","max_error",
        "cptp_witness","unitary_witness",
        "witness_gap","min_eigenvalue",
        "diag_error"
    ])

    wr.writerows(rows)

report = {
    "python": platform.python_version(),
    "numpy": np.__version__,
    "scipy": scipy.__version__,
    "support": len(support),
    "cutoff": 64,
    "max_channel_error": rows[-1][1],
    "cross_solver_error": cross,
    "cptp_witness": rows[-1][2],
    "unitary_witness": rows[-1][3],
    "numerical_unitary_candidate": float(best),
    "analytical_gap": gap,
    "observed_witness_gap": rows[-1][4],
    "computed_perturbation_gap_lower":
        gap-2*rows[-1][1],
    "note": (
        "Finite-cutoff errors are computed "
        "discrepancies, not rigorous truncation bounds."
    )
}

(ROOT/"verification.json").write_text(
    json.dumps(report,indent=2)+"\n"
)

print(json.dumps(report,indent=2))

print(
    "PASS: optimized oscillator realization "
    "and recovery cross-check."
)
