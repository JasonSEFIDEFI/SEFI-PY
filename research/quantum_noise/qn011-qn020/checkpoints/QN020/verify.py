from fractions import Fraction as Q
from pathlib import Path
from random import Random
from math import isqrt
import json
import time

W = (Q(4,5), Q(1,10), Q(1,10))
S = 1 << 56

ONE = (Q(1), Q(0))
I = (Q(0), Q(1))
NEG = (Q(-1), Q(0))
NI = (Q(0), Q(-1))


def mul(a,b):
    return (
        a[0]*b[0]-a[1]*b[1],
        a[0]*b[1]+a[1]*b[0]
    )


def conj(a):
    return (a[0], -a[1])


def rot(t):
    return (
        (1-t*t)/(1+t*t),
        2*t/(1+t*t)
    )


def norm1(a,b):
    return abs(a[0]-b[0])+abs(a[1]-b[1])


def distance(a,b):
    return sum(
        w*norm1(x,y)
        for w,x,y in zip(W,a,b)
    )


def gram(a,b):
    z = [mul(x,conj(y)) for x,y in zip(a,b)]
    return tuple(
        sum(w*v[k] for w,v in zip(W,z))
        for k in (0,1)
    )


def ceilq(x):
    return -((-x.numerator)//x.denominator)


def cluster(features,radius,budget):
    reps, ids, counts = [], [], []
    err_units = 0

    for x in features:
        for j,r in enumerate(reps):
            e = distance(x,r)

            if e <= radius:
                break
        else:
            if len(reps) == budget:
                return None

            j = len(reps)
            reps.append(x)
            counts.append(0)
            e = Q(0)

        ids.append(j)
        counts[j] += 1
        err_units += ceilq(S*e)

    eps = Q(2*err_units,S*len(features))

    return reps, ids, counts, eps


def rational_phase(z):
    x,y = z

    if x == 0 and y == 0:
        return ONE

    sign = -1 if x < 0 else 1
    x,y = sign*x,sign*y

    n = (x*x+y*y)*S*S
    r = Q(isqrt(n.numerator//n.denominator),S)

    if r+x == 0:
        return (Q(0),Q(sign if y>0 else -sign))

    t = (y/(r+x)).limit_denominator(1<<24)

    return tuple(sign*v for v in rot(t))


def solve(reps,m):
    k,d = len(reps),sum(m)

    G = [
        [gram(a,b) for b in reps]
        for a in reps
    ]

    p = [ONE]*k

    # Exact rational coordinate updates.
    for _ in range(12):
        for i in range(k):
            terms = [
                (m[j],mul(G[i][j],p[j]))
                for j in range(k) if j != i
            ]

            h = tuple(
                sum(w*v[c] for w,v in terms)
                for c in (0,1)
            )

            if h != (0,0):
                candidate = rational_phase(h)

                new = sum(
                    x*y for x,y in zip(candidate,h)
                )

                old = sum(
                    x*y for x,y in zip(p[i],h)
                )

                if new >= old:
                    p[i] = candidate

    assert all(x*x+y*y == 1 for x,y in p)

    H = [
        [
            mul(mul(conj(p[i]),G[i][j]),p[j])
            for j in range(k)
        ]
        for i in range(k)
    ]

    A = [[v[0] for v in row] for row in H]
    B = [[v[1] for v in row] for row in H]

    F = sum(
        m[i]*m[j]*A[i][j]
        for i in range(k)
        for j in range(k)
    )/d**2

    a = min(v for row in A for v in row)

    beta = max(
        sum(m[j]*abs(B[i][j]) for j in range(k))
        for i in range(k)
    )

    g = d*a-beta

    if g <= 0:
        return None

    q = sum(
        m[i]*(
            sum(m[j]*B[i][j] for j in range(k))
        )**2
        for i in range(k)
    )/(d*d*g)

    return p,F,q


def sq_interval(lo,hi):
    return (
        0 if lo <= 0 <= hi else min(lo*lo,hi*hi),
        max(lo*lo,hi*hi)
    )


def actual_interval(features,ids,p):
    d = len(features)
    bounds = [0,0]

    for l,w in enumerate(W):
        acc = [0,0]

        for x,j in zip(features,ids):
            z = mul(conj(p[j]),x[l])

            for c in (0,1):
                t = S*z[c]
                acc[c] += t.numerator//t.denominator

        for t in acc:
            lo,hi = sq_interval(t,t+d)
            bounds[0] += w*lo
            bounds[1] += w*hi

    return tuple(Q(v,S*S*d*d) for v in bounds)


def recover(features,radius,budget,target):
    d = len(features)
    found = cluster(features,radius,budget)

    if found is None:
        return {
            "status":"FALLBACK_REQUIRED",
            "reason":"class budget exceeded"
        }

    reps,ids,m,eps = found

    result = solve(reps,m)

    if result is None:
        return {
            "status":"FALLBACK_REQUIRED",
            "reason":"dual certificate unavailable"
        }

    p,F,q = result

    lo,hi = actual_interval(features,ids,p)

    upper = min(
        Q(1),
        Q(ceilq(S*(F+q+eps)),S)
    )

    assert upper >= lo and lo <= hi

    gap = Q(ceilq(S*(upper-lo)),S)

    assert abs(F-lo) <= eps+(hi-lo)

    dense = False

    if d <= 24:
        direct = Q(0)

        errors = [
            distance(x,reps[j])
            for x,j in zip(features,ids)
        ]

        assert 2*sum(errors)/d <= eps

        for i,x in enumerate(features):
            for j,y in enumerate(features):
                G = gram(x,y)
                T = gram(reps[ids[i]],reps[ids[j]])

                assert sum(
                    (a-b)**2 for a,b in zip(G,T)
                ) <= (errors[i]+errors[j])**2

                direct += mul(
                    mul(conj(p[ids[i]]),G),
                    p[ids[j]]
                )[0]

        assert lo <= direct/d**2 <= hi

        dense = True

    return {
        "status": (
            "CERTIFIED" if gap <= target
            else "FALLBACK_REQUIRED"
        ),
        "reason": (
            None if gap <= target
            else "target gap not certified"
        ),
        "logical_dimension":d,
        "actual_distinct_signatures":len(set(features)),
        "discovered_classes":len(reps),
        "class_sizes":m,
        "compressed_matrix_entries":len(reps)**2,
        "normalized_channel_error_upper":float(eps),
        "compressed_optimality_gap_upper":float(q),
        "fidelity_lower":float(lo),
        "global_optimum_upper":float(upper),
        "optimality_gap_upper":float(gap),
        "target_gap":str(target),
        "dense_crosscheck":dense,
        "fidelity_lower_exact":str(lo),
        "optimality_gap_upper_exact":str(gap),
        "normalized_channel_error_upper_exact":str(eps)
    }


def make_data(d,amp,seed):
    base = [
        (ONE,ONE),
        (I,ONE),
        (NEG,ONE),
        (ONE,I),
        (ONE,NEG),
        (I,NI)
    ]

    data = []

    for i in range(d):
        a,b = base[i%6]

        t = amp*Q(2*i+1-d,d)
        u = amp*Q(2*((i*37)%d)+1-d,d)

        data.append((
            ONE,
            mul(a,rot(t)),
            mul(b,rot(u))
        ))

    # The recovery algorithm receives no class labels.
    Random(seed).shuffle(data)

    return data


results = {}
timings = {}

for d,amp in (
    (24,Q(0)),
    (24,Q(1,1000)),
    (1024,Q(1,1000)),
    (4096,Q(1,1000))
):
    data = make_data(d,amp,2026)
    key = f"d{d}_amplitude_{amp}"

    start = time.perf_counter()

    r = recover(
        data,
        Q(1,1000),
        6,
        Q(1,1000)
    )

    timings[key] = time.perf_counter()-start

    assert r["status"] == "CERTIFIED",r
    assert r["discovered_classes"] == 6,r

    if amp:
        assert r["actual_distinct_signatures"] == d

    results[key] = r


# Negative control: insufficient geometric class budget.
separated = [
    (ONE,rot(Q(i,32)),ONE)
    for i in range(32)
]

r = recover(
    separated,
    Q(1,10000),
    6,
    Q(1,1000)
)

assert r["reason"] == "class budget exceeded",r

results["uncompressible_control"] = r


# Negative control: requested precision too strict.
r = recover(
    make_data(24,Q(1,1000),2026),
    Q(1,1000),
    6,
    Q(1,10**12)
)

assert r["reason"] == "target gap not certified",r

results["strict_tolerance_control"] = r


report = {
    "checkpoint":"QN020",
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
    "\nPASS: QN020 — Geometry discovery "
    "with certified recovery"
)
