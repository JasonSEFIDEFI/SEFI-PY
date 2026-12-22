from fractions import Fraction as Q
from pathlib import Path
import json
import math
import time
import numpy as np

W = (Q(4,5), Q(1,10), Q(1,10))
S = 1 << 56
ONE = (Q(1), Q(0))
ZERO = (Q(0), Q(0))
TARGET = Q(1,10**9)


def mul(a,b):
    return (
        a[0]*b[0]-a[1]*b[1],
        a[0]*b[1]+a[1]*b[0]
    )


def conj(a):
    return (a[0],-a[1])


def sub(a,b):
    return (a[0]-b[0],a[1]-b[1])


def scale(a,w):
    return (w*a[0],w*a[1])


def rot(t):
    return (
        (1-t*t)/(1+t*t),
        2*t/(1+t*t)
    )


def ascomplex(a):
    return complex(float(a[0]),float(a[1]))


def floorq(x):
    return x.numerator//x.denominator


def phase(z):
    if not abs(z):
        return ONE

    z = z/abs(z)
    sign = -1 if z.real < 0 else 1
    z *= sign

    t = Q(
        z.imag/(1+z.real)
    ).limit_denominator(1<<24)

    return scale(rot(t),sign)


def samples(d):
    rows = []

    for i in range(d):
        a = rot(Q(2*i+1-d,d))

        b = rot(
            Q(2*((37*i+11)%d)+1-d,d)
        )

        g = rot(
            Q(2*((53*i+7)%d)+1-d,d)
        )

        if i%2:
            g = scale(g,-1)

        rows.append((
            g,
            mul(g,a),
            mul(g,b)
        ))

    assert len(set(rows)) == d

    assert all(
        x*x+y*y == 1
        for row in rows
        for x,y in row
    )

    return rows


def propose(rows):
    d = len(rows)

    Z = np.array([
        [ascomplex(x) for x in row]
        for row in rows
    ])

    w = np.array([float(x) for x in W])

    # Initialize from the dominant environment feature.
    p = Z[:,0].copy()

    # Maintain the small environmental state.
    s = Z.conj().T @ p

    for sweep in range(1,31):
        change = 0.0

        for i in range(d):
            h = np.dot(Z[i]*w,s)-p[i]

            if abs(h):
                new = h/abs(h)
                delta = new-p[i]

                change = max(change,abs(delta))

                s += Z[i].conj()*delta
                p[i] = new

        if change < 1e-12:
            break

    # Convert proposed phases to exact rational unit phases.
    p = [phase(z) for z in p]

    v = np.array([ascomplex(z) for z in p])

    y = np.real(
        v.conj()*(Z@(w*(Z.conj().T@v)))
    )

    return p,y,sweep


def square_bounds(a,b):
    return (
        0 if a <= 0 <= b else min(a*a,b*b),
        max(a*a,b*b)
    )


def fidelity_bounds(rows,p):
    d = len(rows)
    lo = hi = Q(0)

    for j,w in enumerate(W):
        acc = [0,0]

        for row,z in zip(rows,p):
            term = mul(conj(row[j]),z)

            for c in (0,1):
                acc[c] += floorq(S*term[c])

        for a in acc:
            l,h = square_bounds(a,a+d)

            lo += w*l
            hi += w*h

    return lo/(S*S*d*d),hi/(S*S*d*d)


def positive_definite(M):
    A = [row[:] for row in M]

    for k in range(len(A)):
        pivot = A[k][k][0]

        if A[k][k][1] != 0 or pivot <= 0:
            return False

        for i in range(k+1,len(A)):
            for j in range(k+1,len(A)):
                A[i][j] = sub(
                    A[i][j],
                    scale(
                        mul(A[i][k],A[k][j]),
                        1/pivot
                    )
                )

    return True


def certificate(rows,y):
    d,r = len(rows),len(W)

    assert len(y) == d

    if min(y) <= 0:
        return False

    acc = [
        [[0,0] for j in range(r)]
        for i in range(r)
    ]

    # Construct only the small environmental certificate.
    for row,v in zip(rows,y):
        for a in range(r):
            for b in range(a,r):
                z = scale(
                    mul(conj(row[a]),row[b]),
                    1/v
                )

                for c in (0,1):
                    acc[a][b][c] += floorq(S*z[c])

    M = [
        [ZERO for j in range(r)]
        for i in range(r)
    ]

    # Rigorous correction for interval rounding.
    margin = Q(2*r*d,S)

    for a in range(r):
        for b in range(a,r):
            z = tuple(
                -Q(v,S) for v in acc[a][b]
            )

            if a == b:
                z = (
                    z[0]+1/W[a]-margin,
                    z[1]
                )

            M[a][b] = z
            M[b][a] = conj(z)

    return positive_definite(M)


def run(d):
    rows = samples(d)

    # Verify that signatures remain distinct even
    # after removing their common phase.
    relative = {
        (
            mul(conj(row[0]),row[1]),
            mul(conj(row[0]),row[2])
        )
        for row in rows
    }

    assert len(relative) == d

    # Certify that the environmental rank really is 3.
    small_gram = [
        [
            tuple(
                sum(
                    w*mul(x,conj(y))[c]
                    for w,x,y in zip(W,a,b)
                )
                for c in (0,1)
            )
            for b in rows[:3]
        ]
        for a in rows[:3]
    ]

    assert positive_definite(small_gram)

    start = time.perf_counter()

    p,y0,sweeps = propose(rows)

    assert all(
        x*x+y*y == 1 for x,y in p
    )

    lo,hi = fidelity_bounds(rows,p)

    baseline,baseline_hi = fidelity_bounds(
        rows,[ONE]*d
    )

    # Propose a dual point, then certify it independently.
    y = [
        Q(
            math.ceil(
                S*(v+float(TARGET)*d/4)
            ),
            S
        )
        for v in y0
    ]

    assert certificate(rows,y),(
        "dual certificate unavailable"
    )

    upper = sum(y)/d**2
    gap = upper-lo

    assert 0 <= gap <= TARGET,(d,float(gap))
    assert lo > baseline_hi

    dense = False

    # Independent dense fidelity calculation at small d.
    if d <= 16:
        f = Q(0)

        for i in range(d):
            for j in range(d):
                for k,w in enumerate(W):
                    g = mul(
                        rows[i][k],
                        conj(rows[j][k])
                    )

                    f += w*mul(
                        mul(conj(p[i]),g),
                        p[j]
                    )[0]

        assert lo <= f/d**2 <= hi

        dense = True

    return {
        "dimension":d,
        "distinct_signatures":len(set(rows)),
        "distinct_relative_signatures":len(relative),
        "exact_environment_rank":len(W),
        "environment_factor_width":len(W),
        "feature_entries":d*len(W),
        "dense_entries":d*d,
        "certificate_matrix_entries":len(W)**2,
        "sweeps":sweeps,
        "uncorrected_fidelity_lower":float(baseline),
        "uncorrected_fidelity_upper":float(baseline_hi),
        "recovery_fidelity_lower":float(lo),
        "global_optimum_upper":float(upper),
        "optimality_gap_upper":float(gap),
        "gap_exact":str(gap),
        "dual_psd_certified":True,
        "dense_fidelity_crosscheck":dense
    },time.perf_counter()-start


results = {}
timings = {}

for d in (16,256,4096):
    results[str(d)],timings[str(d)] = run(d)


# Negative control: reject an invalid dual certificate.
assert not certificate(
    [(ONE,ONE,ONE)]*4,
    [Q(1,100)]*4
)

results["invalid_dual_control"] = {
    "status":"REJECTED"
}

report = {
    "checkpoint":"QN021",
    "status":"PASS",
    "results":results
}

out = Path(__file__).resolve().parent

(out/"verification.json").write_text(
    json.dumps(report,indent=2)+"\n"
)

(out/"benchmark_results.json").write_text(
    json.dumps(timings,indent=2)+"\n"
)

print(json.dumps(report,indent=2))
print(json.dumps(timings,indent=2))

print(
    "\nPASS: QN021 — Environment-factorized "
    "certified recovery"
)
