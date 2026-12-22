from fractions import Fraction as Q
from pathlib import Path

import numpy as np
import json
import time
import math

S = 1 << 56

ONE = (Q(1),Q(0))

I = [
    [Q(i==j) for j in range(3)]
    for i in range(3)
]


def mm(A,B):
    return [
        [
            sum(
                A[i][k]*B[k][j]
                for k in range(3)
            )
            for j in range(3)
        ]
        for i in range(3)
    ]


def tr(A):
    return [list(x) for x in zip(*A)]


def det(A):
    return (
        A[0][0]*(
            A[1][1]*A[2][2]-A[1][2]*A[2][1]
        )
        -A[0][1]*(
            A[1][0]*A[2][2]-A[1][2]*A[2][0]
        )
        +A[0][2]*(
            A[1][0]*A[2][1]-A[1][1]*A[2][0]
        )
    )


def rz(c,s):
    return [
        [c,-s,0],
        [s,c,0],
        [0,0,1]
    ]


def rx(c,s):
    return [
        [1,0,0],
        [0,c,-s],
        [0,s,c]
    ]


def ry(c,s):
    return [
        [c,0,s],
        [0,1,0],
        [-s,0,c]
    ]


def dz(l):
    return [
        [l,0,0],
        [0,l,0],
        [0,0,1]
    ]


A = rx(Q(3,5),Q(4,5))
B = ry(Q(5,13),Q(12,13))
C = rx(Q(4,5),Q(3,5))

H = [
    [0,0,1],
    [0,-1,0],
    [1,0,0]
]

PHI = (Q(3,5),Q(4,5))


def phase(z):
    if abs(z) == 0:
        return ONE

    z /= abs(z)

    sign = -1 if z.real < 0 else 1
    z *= sign

    t = Q(
        z.imag/(1+z.real)
    ).limit_denominator(1<<20)

    return (
        sign*(1-t*t)/(1+t*t),
        sign*2*t/(1+t*t)
    )


def ideal(gates):
    T = I

    for U in gates:
        assert mm(U,tr(U)) == I
        assert det(U) == 1

        T = mm(U,T)

    return T


def actual(gates,l,schedule):
    M = I

    D = dz(l)

    noise = mm(D,rz(*PHI))

    for U,(c,s) in zip(gates,schedule):
        assert c*c+s*s == 1

        # Applied correction: desired residual phase
        # minus the coherent noise phase.
        correction = mm(
            rz(c,s),
            rz(PHI[0],-PHI[1])
        )

        layer = mm(
            mm(correction,noise),
            U
        )

        assert layer == mm(
            mm(D,rz(c,s)),
            U
        )

        M = mm(layer,M)

    return M


def fidelity(T,M):
    return (
        1+sum(
            T[i][j]*M[i][j]
            for i in range(3)
            for j in range(3)
        )
    )/4


def propose(gates,l):
    gates = [
        np.array(U,float)
        for U in gates
    ]

    d = np.array(dz(float(l)),float)

    T = np.eye(3)

    for U in gates:
        T = U@T

    n = len(gates)

    p = [(1.,0.)]*n

    value = None

    for sweeps in range(1,151):

        # Backward products.
        layers = [
            d@np.array(rz(*z),float)@U
            for z,U in zip(p,gates)
        ]

        suffix = [None]*(n+1)

        suffix[n] = np.eye(3)

        for j in range(n-1,-1,-1):
            suffix[j] = (
                suffix[j+1]@layers[j]
            )

        # Forward updates using the cached suffix.
        prefix = np.eye(3)

        for j,U in enumerate(gates):
            left = suffix[j+1]@d
            right = U@prefix

            def score(c,s):
                return np.sum(
                    T*(
                        left
                        @np.array(rz(c,s),float)
                        @right
                    )
                )

            a = score(1.,0.)-score(-1.,0.)

            b = score(0.,1.)-score(0.,-1.)

            h = np.hypot(a,b)

            if h > 1e-15:
                p[j] = (a/h,b/h)

            prefix = (
                d
                @np.array(rz(*p[j]),float)
                @right
            )

        new = (1+np.sum(T*prefix))/4

        if (
            value is not None
            and abs(new-value) < 1e-14
        ):
            break

        value = new

    return [
        phase(complex(c,s))
        for c,s in p
    ],sweeps


def floor_grid(x):
    v = x*S

    return Q(
        v.numerator//v.denominator,
        S
    )


def test(name,gates,l,eta,expect_gain):
    start = time.perf_counter()

    n = len(gates)

    T = ideal(gates)

    # Exact locally optimal correction.
    baseline = actual(
        gates,l,[ONE]*n
    )

    F0 = fidelity(T,baseline)

    schedule,sweeps = propose(gates,l)

    # Exact rational evaluation of proposed schedule.
    M = actual(gates,l,schedule)

    F = fidelity(T,M)

    if F < F0:
        schedule = [ONE]*n
        M = baseline
        F = F0

    gain = F-F0

    # Local gate fidelity is maximized at zero
    # residual phase for positive l.
    local = (1+l)/2

    assert fidelity(I,dz(l)) == local

    # Independent six-state quantum fidelity check.
    pairs = []

    for j in range(3):
        for sign in (-1,1):
            ideal_out = [
                sign*T[i][j]
                for i in range(3)
            ]

            actual_out = [
                sign*M[i][j]
                for i in range(3)
            ]

            pairs.append(
                (
                    1+sum(
                        a*b for a,b in zip(
                            ideal_out,actual_out
                        )
                    )
                )/2
            )

    average = sum(pairs)/6

    assert average == (2*F+1)/3

    # Candidate: dephasing-factor drift and residual
    # rotation chord distance <= eta each.
    # Oracle local baseline: phase drift is corrected,
    # leaving only dephasing-factor drift.
    robust = gain-Q(3,4)*n*3*eta

    if expect_gain:
        assert gain > 0

        assert robust > 0,(
            name,float(robust)
        )
    else:
        assert gain == 0,(
            name,float(gain)
        )

    return {
        "gates":n,
        "dephasing_factor":str(l),
        "locally_optimal_gate_entanglement_fidelity":
            float(local),
        "locally_corrected_circuit_fidelity":
            float(F0),
        "circuit_aware_entanglement_fidelity":
            float(F),
        "circuit_aware_average_state_fidelity":
            float(average),
        "exact_improvement_lower":
            str(floor_grid(gain)),
        "entanglement_fidelity_improvement":
            float(gain),
        "drift_radius_each":
            str(eta),
        "robust_improvement_lower":
            float(robust),
        "robust_improvement_certified":
            robust > 0,
        "sweeps":sweeps,
        "six_state_crosscheck":True,
        "residual_phase_schedule":[
            [str(c),str(s)]
            for c,s in schedule
        ]
    },time.perf_counter()-start


results = {}
timings = {}

cases = [
    (
        "moderate_12",
        [A,B,C]*4,
        Q(4,5),
        Q(1,10000),
        True
    ),
    (
        "moderate_24",
        [A,B,C]*8,
        Q(4,5),
        Q(1,10000),
        True
    ),
    (
        "strong_6",
        [H,A,B]*2,
        Q(3,5),
        Q(1,10000),
        True
    ),
    (
        "weak_12",
        [A,B,C]*4,
        Q(19,20),
        Q(1,1000000),
        True
    ),
    (
        "commuting_control",
        [rz(Q(3,5),Q(4,5))]*6,
        Q(4,5),
        Q(0),
        False
    ),
    (
        "unitary_control",
        [A,B,C]*2,
        Q(1),
        Q(0),
        False
    )
]

for name,gates,l,eta,expected in cases:
    r,t = test(
        name,gates,l,eta,expected
    )

    results[name] = r
    timings[name] = t

    print(
        name,
        {
            k:v for k,v in r.items()
            if k != "residual_phase_schedule"
        },
        flush=True
    )

report = {
    "checkpoint":"QN025",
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
    "PASS: QN025 — Circuit-aware "
    "certified quantum processing"
)
