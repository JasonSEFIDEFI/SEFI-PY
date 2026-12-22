from fractions import Fraction as Q
from pathlib import Path
from tempfile import TemporaryDirectory
from contextlib import redirect_stdout

import io
import json
import math
import runpy
import shutil
import time
import numpy as np

ROOT = Path(__file__).resolve().parent

# Reuse QN021 in an isolated directory.
with TemporaryDirectory() as tmp:
    source = ROOT.parent/"QN021"/"verify.py"
    isolated = Path(tmp)/"verify.py"

    shutil.copy2(source,isolated)

    with redirect_stdout(io.StringIO()):
        api = runpy.run_path(str(isolated))

mul,conj,sub,scale = (
    api[k] for k in ("mul","conj","sub","scale")
)

ONE = api["ONE"]
ZERO = (Q(0),Q(0))
S = api["S"]
HIDDEN_W = tuple(api["W"])

pd = api["positive_definite"]
cert = api["certificate"]
fidelity = api["fidelity_bounds"]

TARGET = Q(1,100)
TAU = Q(1,10**9)


def gram(a,b,w):
    terms = [
        scale(mul(x,conj(y)),v)
        for x,y,v in zip(a,b,w)
    ]

    return tuple(
        sum(z[c] for z in terms)
        for c in (0,1)
    )


def rounded(z,eta):
    if not eta:
        return z

    step = eta/2

    return tuple(
        step*round(x/step)
        for x in z
    )


def observation(hidden,eta,rho,anchors):
    cache = {}

    def truth(i,j):
        if i == j:
            return ONE

        return scale(
            gram(hidden[i],hidden[j],HIDDEN_W),
            1-rho
        )

    def observe(i,j):
        if i == j:
            return ONE

        if i > j:
            return conj(observe(j,i))

        if (i,j) not in cache:
            exact = truth(i,j)
            value = rounded(exact,eta)

            assert sum(
                (x-y)**2
                for x,y in zip(exact,value)
            ) <= eta**2

            cache[i,j] = value

        return cache[i,j]

    B = [
        [observe(i,j) for j in anchors]
        for i in range(len(hidden))
    ]

    A = [B[i][:] for i in anchors]

    return A,B,truth,len(cache)


def anchor_factor(A,B,anchors,eta):
    d,r = len(B),len(A)

    lam = Q(1)

    # Certify a spectral margin by exact arithmetic.
    while lam > r*eta:
        shifted = [
            [
                sub(A[i][j],(lam,Q(0)))
                if i == j else A[i][j]
                for j in range(r)
            ]
            for i in range(r)
        ]

        if pd(shifted):
            break

        lam /= 2

    if lam <= r*eta:
        return None

    Z = [[] for _ in B]
    W = []

    for k,pivot in enumerate(anchors):
        z0 = sub(
            A[k][k],
            gram(Z[pivot],Z[pivot],W)
        )

        w = z0[0]

        assert z0[1] == 0 and w > 0

        col = [
            scale(
                sub(
                    B[i][k],
                    gram(Z[i],Z[pivot],W)
                ),
                1/w
            )
            for i in range(d)
        ]

        for i,z in enumerate(col):
            Z[i].append(z)

        W.append(w)

    L = [Z[i] for i in anchors]

    ell = []

    for row in Z:
        t = [ZERO]*r

        for j in reversed(range(r)):
            z = row[j]

            for k in range(j+1,r):
                z = sub(
                    z,mul(t[k],L[k][j])
                )

            t[j] = z

        ell.append(
            sum(abs(x)+abs(y) for x,y in t)
        )

    lam_true = lam-r*eta

    def bound(a,b):
        return (
            eta*(a+b+a*b)
            + r*eta**2*(1+a)*(1+b)/lam_true
        )

    mean = sum(ell)/d

    eps = bound(mean,mean)

    diagonal = [
        gram(z,z,W)[0]
        for z in Z
    ]

    q = [
        1-h+bound(a,a)
        for h,a in zip(diagonal,ell)
    ]

    if min(q) < 0:
        return None

    residual = min(Q(1),sum(q)/d)

    return Z,W,lam,eps,residual


def recovery(Z,W):
    cert.__globals__["W"] = tuple(W)
    fidelity.__globals__["W"] = tuple(W)

    d = len(Z)

    X = np.array([
        [api["ascomplex"](z) for z in row]
        for row in Z
    ])

    w = np.array([
        float(v) for v in W
    ])

    diag = np.sum(abs(X)**2*w,axis=1)

    p = np.array([
        z/abs(z) if abs(z) else 1+0j
        for z in X[:,0]
    ])

    s = X.conj().T @ p

    for sweep in range(1,41):
        change = 0.0

        for i in range(d):
            h = np.dot(X[i]*w,s)-diag[i]*p[i]

            if abs(h):
                z = h/abs(h)
                diff = z-p[i]

                change = max(change,abs(diff))

                s += X[i].conj()*diff
                p[i] = z

        if change < 1e-12:
            break

    p = [api["phase"](z) for z in p]

    assert all(
        x*x+y*y == 1
        for x,y in p
    )

    lo,hi = fidelity(Z,p)

    v = np.array([
        api["ascomplex"](z)
        for z in p
    ])

    y0 = np.real(
        v.conj()*(X@(w*(X.conj().T@v)))
    )

    y = [
        Q(
            math.ceil(
                S*(a+float(TAU)*d/4)
            ),
            S
        )
        for a in y0
    ]

    if not cert(Z,y):
        return None

    upper = sum(y)/d**2

    if not 0 <= upper-lo <= TAU:
        return None

    return p,lo,upper,sweep


def test(d,eta,rho,anchors):
    hidden = api["samples"](d)

    start = time.perf_counter()

    A,B,truth,observed = observation(
        hidden,eta,rho,anchors
    )

    f = anchor_factor(A,B,anchors,eta)

    report = {
        "dimension":d,
        "anchors":len(anchors),
        "observed_entries":observed,
        "measurement_radius":str(eta),
        "unresolved_identity_weight_in_test":str(rho)
    }

    if f is None:
        report.update(
            status="FALLBACK_REQUIRED",
            reason="Anchor certification unavailable"
        )

        return report,time.perf_counter()-start

    Z,W,lam,eps,residual = f

    result = recovery(Z,W)

    if result is None:
        report.update(
            status="FALLBACK_REQUIRED",
            reason="Nominal recovery certificate unavailable"
        )

        return report,time.perf_counter()-start

    p,lo,upper,sweeps = result

    lower = max(Q(0),lo-eps)

    global_upper = min(
        Q(1),
        upper+eps+residual
    )

    gap = global_upper-lower

    assert gap >= 0

    dense = False

    if d <= 16:
        actual = sum(
            mul(
                mul(conj(p[i]),truth(i,j)),
                p[j]
            )[0]
            for i in range(d)
            for j in range(d)
        )/d**2

        assert lower <= actual <= global_upper

        dense = True

    report.update(
        status=(
            "CERTIFIED"
            if gap <= TARGET
            else "FALLBACK_REQUIRED"
        ),
        reason=(
            None
            if gap <= TARGET
            else "Robust gap exceeds tolerance"
        ),
        anchor_eigenvalue_lower=float(lam),
        nominal_projection_error_upper=float(eps),
        unresolved_trace_fraction_upper=float(residual),
        fidelity_lower=float(lower),
        global_optimum_upper=float(global_upper),
        optimality_gap_upper=float(gap),
        gap_exact=str(gap),
        nominal_gap_upper=float(upper-lo),
        sweeps=sweeps,
        dense_fidelity_crosscheck=dense
    )

    return report,time.perf_counter()-start


results = {}
timings = {}

cases = [
    (
        "small_noisy",
        16,Q(1,100000),Q(0),
        [0,14,13],
        "CERTIFIED"
    ),
    (
        "large_noisy",
        4096,Q(1,100000),Q(0),
        [0,4095,110],
        "CERTIFIED"
    ),
    (
        "large_full_rank",
        4096,Q(1,100000),Q(1,1000),
        [0,4095,110],
        "CERTIFIED"
    ),
    (
        "excessive_uncertainty",
        16,Q(1,100),Q(0),
        [0,14,13],
        "FALLBACK_REQUIRED"
    ),
    (
        "insufficient_anchors",
        16,Q(0),Q(0),
        [0,14],
        "FALLBACK_REQUIRED"
    )
]

for name,d,eta,rho,anchors,expected in cases:
    r,t = test(d,eta,rho,anchors)

    print(name,r,flush=True)

    assert r["status"] == expected,r

    results[name] = r
    timings[name] = t

report = {
    "checkpoint":"QN023",
    "status":"PASS",
    "results":results
}

(ROOT/"verification.json").write_text(
    json.dumps(report,indent=2)+"\n"
)

(ROOT/"benchmark_results.json").write_text(
    json.dumps(timings,indent=2)+"\n"
)

print(json.dumps(timings,indent=2))

print(
    "PASS: QN023 — Robust partial-observation "
    "certified recovery"
)
