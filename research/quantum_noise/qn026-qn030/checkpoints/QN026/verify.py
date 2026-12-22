from fractions import Fraction as Q
from itertools import product
from math import lcm, hypot
from pathlib import Path
from time import perf_counter
import json
import numpy as np

I = np.eye(4, dtype=int)
E = np.eye(16, dtype=int)

ZERO = (Q(1), Q(0))
A = (Q(3,5), Q(4,5))
B = (Q(5,13), Q(12,13))
C = (Q(4,5), Q(3,5))


def rot(axis, cs):
    c, s = cs
    r = np.eye(4, dtype=object)

    a, b = {
        "X": (2,3),
        "Y": (3,1),
        "Z": (1,2)
    }[axis]

    r[a,a], r[b,b] = c, c
    r[a,b], r[b,a] = -s, s

    return r


def local(axis, q, cs):
    r = rot(axis, cs)
    return np.kron(r,I) if q == 0 else np.kron(I,r)


p = [
    np.eye(2),
    np.array([[0,1],[1,0]]),
    np.array([[0,-1j],[1j,0]]),
    np.diag([1,-1])
]

P = [np.kron(a,b) for a in p for b in p]

CX = np.array([
    [1,0,0,0],
    [0,1,0,0],
    [0,0,0,1],
    [0,0,1,0]
])

CX01 = np.array([
    [
        round((np.trace(a@CX@b@CX.T)/4).real)
        for b in P
    ]
    for a in P
])

assert np.array_equal(CX01.T@CX01,E)


def diagonal_noise(w):
    assert sum(w) == 1
    assert min(w) >= 0
    assert w[0] > Q(1,2)

    d = []

    for a,b in product(range(4),repeat=2):
        x = -1 if a in (1,2) else 1
        y = -1 if b in (1,2) else 1

        d.append(
            w[0] + w[1]*x + w[2]*y + w[3]*x*y
        )

    assert min(d) > 0
    assert sum(d) == 16*w[0]

    return np.array(d,dtype=object)


def scaled(m):
    den = lcm(*(Q(v).denominator for v in m.flat))

    n = np.array([
        int(Q(v)*den) for v in m.flat
    ],dtype=object)

    return n.reshape(m.shape),den


def compose(items):
    n,d = E.astype(object),1

    for m in items:
        a,b = scaled(m)
        n,d = a@n,b*d

    return n,d


def unit_phase(c,s):
    norm = hypot(c,s)

    if norm == 0:
        return ZERO

    c,s = c/norm,s/norm

    sign = 1 if c >= 0 else -1
    c,s = sign*c,sign*s

    t = Q(s/(1+c)).limit_denominator(1<<20)

    return (
        sign*(1-t*t)/(1+t*t),
        sign*2*t/(1+t*t)
    )


def noisy_layer(g,d,ph):
    r = np.kron(
        rot("Z",ph[0]),
        rot("Z",ph[1])
    )

    return d[:,None]*(r@g)


def exact_fidelity(gs,d,phases):
    tn,td = compose(gs)

    mn,md = compose(
        noisy_layer(g,d,ph)
        for g,ph in zip(gs,phases)
    )

    return Q(sum((tn*mn).flat),16*td*md)


def optimize(gs,d,max_sweeps=200):
    gs = [np.asarray(g,float) for g in gs]
    d = np.asarray(d,float)

    n = len(gs)
    target = np.eye(16)

    for g in gs:
        target = g@target

    def layer(i,ph):
        r = np.kron(
            np.asarray(rot("Z",ph[0]),float),
            np.asarray(rot("Z",ph[1]),float)
        )
        return d[:,None]*(r@gs[i])

    def score(m):
        return float(np.sum(target*m)/16)

    ph = [[ZERO,ZERO] for _ in gs]
    layers = [layer(i,v) for i,v in enumerate(ph)]

    previous = -1.0

    for sweep in range(1,max_sweeps+1):
        suffix = [None]*(n+1)
        suffix[n] = np.eye(16)

        for i in range(n-1,-1,-1):
            suffix[i] = suffix[i+1]@layers[i]

        prefix = np.eye(16)

        for i in range(n):
            for q in range(2):

                def evaluate(c,s):
                    trial = ph[i].copy()
                    trial[q] = (c,s)

                    return score(
                        suffix[i+1] @
                        layer(i,trial) @
                        prefix
                    )

                a = evaluate(1,0)-evaluate(-1,0)
                b = evaluate(0,1)-evaluate(0,-1)

                proposal = unit_phase(a,b)

                if (
                    evaluate(*proposal)
                    > evaluate(*ph[i][q])+1e-15
                ):
                    assert (
                        proposal[0]**2 + proposal[1]**2 == 1
                    )

                    ph[i][q] = proposal

            layers[i] = layer(i,ph[i])
            prefix = layers[i]@prefix

        now = score(prefix)

        if now-previous < 1e-13:
            break

        previous = now

    return ph,sweep


def reduced_purity(gs):
    tn,td = compose(gs)

    v = np.zeros(16,dtype=object)
    v[[0,3,12,15]] = 1

    r = tn@v

    return (
        1+sum(Q(r[i],td)**2 for i in (4,8,12))
    )/2


def local_u(axis,q,cs):
    c,s = map(float,cs)
    theta = np.arctan2(s,c)

    u = (
        np.cos(theta/2)*p[0]
        - 1j*np.sin(theta/2)
        * p[{"X":1,"Y":2,"Z":3}[axis]]
    )

    return (
        np.kron(u,p[0])
        if q == 0 else np.kron(p[0],u)
    )


def unitary_for(g):
    if np.array_equal(g,CX01):
        return CX.astype(complex)

    for axis,q,cs in product(
        ("X","Y","Z"),range(2),(A,B,C)
    ):
        if np.array_equal(g,local(axis,q,cs)):
            return local_u(axis,q,cs)

    raise ValueError("unknown gate")


def kraus_check(gs,w,phases):
    us = [unitary_for(g) for g in gs]

    T = np.eye(4,dtype=complex)

    for u in us:
        T = u@T

    err = [P[0],P[12],P[3],P[15]]

    rs = [
        local_u("Z",0,ph[0]) @
        local_u("Z",1,ph[1])
        for ph in phases
    ]

    f = 0.0

    for path in product(range(4),repeat=len(us)):
        V = np.eye(4,dtype=complex)
        prob = 1.0

        for k,j in enumerate(path):
            V = err[j]@rs[k]@us[k]@V
            prob *= float(w[j])

        f += prob*abs(np.trace(T.conj().T@V)/4)**2

    return f


def liouville_check(gs,w,phases):

    def superop(u):
        return np.kron(u.conj(),u)

    T = np.eye(16,dtype=complex)
    M = T.copy()

    errors = [P[0],P[12],P[3],P[15]]

    noise = sum(
        float(v)*superop(e)
        for v,e in zip(w,errors)
    )

    for g,ph in zip(gs,phases):
        U = unitary_for(g)

        R = (
            local_u("Z",0,ph[0]) @
            local_u("Z",1,ph[1])
        )

        G = superop(U)

        T = G@T
        M = noise@superop(R)@G@M

    f = np.trace(T.conj().T@M)/16

    assert abs(f.imag) < 1e-12

    return float(f.real)


def floor_bound(x):
    d = 1<<60

    return Q(
        (x*d).numerator//(x*d).denominator,
        d
    )


def run(name,gs,w,delta,eta,positive=False,cross=False):
    start = perf_counter()

    d = diagonal_noise(w)
    n = len(gs)

    base = [[ZERO,ZERO] for _ in gs]

    ph,sweeps = optimize(gs,d)

    f0 = exact_fidelity(gs,d,base)
    f1 = exact_fidelity(gs,d,ph)

    if f1 < f0:
        ph,f1 = base,f0

    gain = f1-f0
    robust = gain-n*(4*delta+2*eta)

    purity = reduced_purity(gs)

    assert 0 <= f0 <= f1 <= 1
    assert w[0]-delta > Q(1,2)

    if positive is True:
        assert gain > 0 and robust > 0 and purity < 1
    elif positive is False:
        assert gain == 0
    elif positive == "uncertain":
        assert gain > 0 and robust <= 0

    assert abs(
        liouville_check(gs,w,ph)-float(f1)
    ) < 1e-12

    assert abs(
        liouville_check(gs,w,base)-float(f0)
    ) < 1e-12

    if cross:
        probe = [[A,B] for _ in gs]

        assert abs(
            kraus_check(gs,w,probe)
            - float(exact_fidelity(gs,d,probe))
        ) < 1e-12

        assert abs(
            kraus_check(gs,w,ph)-float(f1)
        ) < 1e-12

        assert abs(
            kraus_check(gs,w,base)-float(f0)
        ) < 1e-12

    result = {
        "gates": n,
        "correction_slots_each": 2*n,
        "local_optimal_entanglement_fidelity": str(w[0]),
        "correlated_Z_errors": w[0]*w[3]!=w[1]*w[2],
        "ideal_output_entangled_on_00": purity<1,
        "ideal_reduced_purity": str(purity),
        "local_baseline": float(f0),
        "circuit_aware": float(f1),
        "average_state_fidelity": float((4*f1+1)/5),
        "improvement": float(gain),
        "exact_improvement_lower": str(floor_bound(gain)),
        "per_layer_probability_TV_radius": str(delta),
        "each_local_phase_chord_radius": str(eta),
        "robust_improvement_lower": float(robust),
        "robust_improvement_lower_exact": str(
            floor_bound(robust)
        ),
        "robust_advantage_certified": robust>0,
        "sweeps": sweeps,
        "independent_liouville_crosscheck": True,
        "independent_kraus_crosscheck": cross
    }

    print(name,result,flush=True)

    schedule = [
        [[str(c),str(s)] for c,s in layer]
        for layer in ph
    ]

    return result,perf_counter()-start,schedule


if __name__ == "__main__":

    seq = [
        local("X",1,A),
        local("Y",1,B),
        CX01,
        local("Z",1,B),
        local("X",1,C),
        local("Y",0,A),
        CX01,
        local("Z",1,C)
    ]

    alt = [
        local("Y",0,A),
        CX01,
        local("X",1,B)
    ]

    moderate = (
        Q(4,5),Q(7,100),Q(7,100),Q(3,50)
    )

    weak = (
        Q(97,100),Q(1,100),Q(1,100),Q(1,100)
    )

    strong = (
        Q(7,10),Q(1,10),Q(1,10),Q(1,10)
    )

    independent = (
        Q(81,100),Q(9,100),Q(9,100),Q(1,100)
    )

    radius = Q(1,1000000)

    cases = [
        (
            "correlated_8",
            seq,moderate,radius,radius,True,False
        ),
        (
            "correlated_16",
            seq*2,moderate,radius,radius,True,False
        ),
        (
            "strong_8",
            seq,strong,radius,radius,True,False
        ),
        (
            "weak_8",
            seq,weak,Q(1,10**9),Q(1,10**9),True,False
        ),
        (
            "independent_8",
            seq,independent,radius,radius,True,False
        ),
        (
            "short_kraus_check",
            alt,moderate,Q(0),Q(0),None,True
        ),
        (
            "excessive_uncertainty_control",
            seq,moderate,Q(1,100),Q(1,100),
            "uncertain",False
        ),
        (
            "commuting_control",
            [local("Z",0,A),local("Z",1,B)]*3,
            moderate,Q(0),Q(0),False,False
        ),
        (
            "unitary_control",
            seq,(Q(1),Q(0),Q(0),Q(0)),
            Q(0),Q(0),False,False
        )
    ]

    results = {}
    timings = {}
    schedules = {}

    for name,*args in cases:
        results[name],timings[name],schedules[name] = run(
            name,*args
        )

    report = {
        "checkpoint": "QN026",
        "status": "PASS",
        "exact_arithmetic": True,
        "global_schedule_optimality_certified": False,
        "results": results
    }

    Path("verification.json").write_text(
        json.dumps(report,indent=2)+"\n"
    )

    Path("phase_schedules.json").write_text(
        json.dumps(schedules,indent=2)+"\n"
    )

    Path("benchmark_results.json").write_text(
        json.dumps(timings,indent=2)+"\n"
    )

    print(json.dumps(timings,indent=2))

    print(
        "PASS: QN026 — Entangling circuit-aware quantum processing"
    )
