from fractions import Fraction as Q
from pathlib import Path

import numpy as np
import json
import math
import time

ONE = (Q(1),Q(0))
ZERO = (Q(0),Q(0))

S = 1 << 56
TARGET = Q(1,10**10)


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


def ascomplex(z):
    return complex(float(z[0]),float(z[1]))


def phase(z):
    if not abs(z):
        return ONE

    z /= abs(z)

    sign = -1 if z.real < 0 else 1
    z *= sign

    return scale(
        rot(
            Q(
                z.imag/(1+z.real)
            ).limit_denominator(1<<24)
        ),
        sign
    )


def power(z,n):
    out = ONE

    while n:
        if n&1:
            out = mul(out,z)

        z = mul(z,z)
        n //= 2

    return out


def data(d):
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

    return rows


def channel(d,w):
    rows = data(d)

    assert sum(w) == 1 and min(w) >= 0

    assert all(
        x*x+y*y == 1
        for row in rows
        for x,y in row
    )

    G = [
        [
            tuple(
                sum(
                    q*mul(x,conj(y))[c]
                    for q,x,y in zip(w,a,b)
                )
                for c in (0,1)
            )
            for b in rows
        ]
        for a in rows
    ]

    return G,[a[0] for a in rows]


def fidelity(G,p):
    d = len(G)

    return sum(
        mul(
            mul(conj(p[i]),G[i][j]),
            p[j]
        )[0]
        for i in range(d)
        for j in range(d)
    )/d**2


def pd(A):
    A = [row[:] for row in A]

    for k in range(len(A)):
        v = A[k][k][0]

        if A[k][k][1] or v <= 0:
            return False

        for i in range(k+1,len(A)):
            for j in range(k+1,len(A)):
                A[i][j] = sub(
                    A[i][j],
                    scale(
                        mul(A[i][k],A[k][j]),
                        1/v
                    )
                )

    return True


def dual_cert(G,y,p=None,alpha=Q(0)):
    d = len(G)

    A = [
        [ZERO for _ in G]
        for _ in G
    ]

    margin = Q(2*d,S)

    for i in range(d):
        for j in range(i,d):
            z = sub(
                (y[i]-margin,Q(0))
                if i == j else ZERO,
                G[i][j]
            )

            if p is not None:
                P = sub(
                    ONE if i == j else ZERO,
                    scale(
                        mul(p[i],conj(p[j])),
                        Q(1,d)
                    )
                )

                z = sub(z,scale(P,alpha))

            z = tuple(
                Q(
                    (S*x).numerator//(S*x).denominator,
                    S
                )
                for x in z
            )

            A[i][j] = z
            A[j][i] = conj(z)

    return pd(A)


def optimize(G,init):
    d = len(G)

    X = np.array([
        [ascomplex(z) for z in row]
        for row in G
    ])

    p = np.array([
        ascomplex(z) for z in init
    ])

    for sweep in range(1,101):
        change = 0.0

        for i in range(d):
            h = X[i]@p-p[i]

            if abs(h):
                z = h/abs(h)

                change = max(
                    change,abs(z-p[i])
                )

                p[i] = z

        if change < 1e-13:
            break

    p = [phase(z) for z in p]

    assert all(
        x*x+y*y == 1
        for x,y in p
    )

    v = np.array([
        ascomplex(z) for z in p
    ])

    y0 = np.real(
        v.conj()*(X@v)
    )

    y = [
        Q(
            math.ceil(
                S*(a+float(TARGET)*d/4)
            ),
            S
        )
        for a in y0
    ]

    F = fidelity(G,p)

    upper = min(
        Q(1),
        sum(y)/d**2
    )

    if (
        not dual_cert(G,y)
        or not 0 <= upper-F <= TARGET
    ):
        return p,F,None,sweep,y

    return p,F,upper,sweep,y


def study(d,w,horizons):
    G,g = channel(d,w)

    p0,F0,U0,_,y0 = optimize(G,g)

    assert U0 is not None

    # Certify closeness of every one-cycle competitor
    # whose fidelity is at least F0.
    alpha = Q(d,4)

    assert dual_cert(
        G,y0,p0,alpha
    )

    tau = sum(y0)/d**2-F0

    a = 2*d*tau*S*S/alpha

    distance_bound = Q(
        math.isqrt(
            a.numerator//a.denominator
        )+1,
        S
    )

    reports = []

    for n in horizons:
        T = [
            [power(z,n) for z in row]
            for row in G
        ]

        myopic = [
            power(z,n) for z in p0
        ]

        F_m = fidelity(T,myopic)

        F_u = fidelity(T,[ONE]*d)

        pp,F_h,U_h,sweep,_ = optimize(
            T,myopic
        )

        assert U_h is not None

        if F_h < F_m:
            # The original one-cycle certificate
            # remains valid at horizon one.
            assert n == 1

            F_h,U_h = F0,U0

        competitor_upper = min(
            Q(1),
            F_m+2*n*distance_bound
        )

        strict = F_h > competitor_upper

        if n >= 8:
            assert strict

        if n >= 2:
            assert F_h > F_m

        row = {
            "cycles":n,
            "uncorrected":float(F_u),
            "repeated_one_step":float(F_m),
            "horizon_fidelity":float(F_h),
            "improvement":float(F_h-F_m),
            "gap":float(U_h-F_h),
            "sweeps":sweep,
            "all_at_least_as_good_one_cycle_repeat_upper":
                float(competitor_upper),
            "advantage_over_all_certified":strict,
            "certified_advantage_lower":float(
                max(Q(0),F_h-competitor_upper)
            )
        }

        print(d,row,flush=True)

        reports.append(row)

    return reports


results = {}
timings = {}

for d in (4,8,16):
    t = time.perf_counter()

    results[str(d)] = study(
        d,
        (Q(9,10),Q(7,100),Q(3,100)),
        [1,2,4,8,16,32]
    )

    timings[str(d)] = time.perf_counter()-t


# Pure coherent phase disturbance: perfect recovery
# must remain possible after repeated cycles.
G,g = channel(
    4,(Q(1),Q(0),Q(0))
)

T = [
    [power(z,64) for z in row]
    for row in G
]

p = [power(z,64) for z in g]

assert fidelity(T,p) == 1

results["reversible_phase_control"] = {
    "cycles":64,
    "fidelity_exact":"1"
}

report = {
    "checkpoint":"QN024",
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

print(json.dumps(timings,indent=2))

print(
    "PASS: QN024 — Horizon-aware "
    "certified quantum recovery"
)
