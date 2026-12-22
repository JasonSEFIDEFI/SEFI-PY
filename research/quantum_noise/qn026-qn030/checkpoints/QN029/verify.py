from fractions import Fraction as Q
from itertools import product, combinations
from math import hypot
from pathlib import Path
from time import perf_counter
import json
import numpy as np

ZERO = (Q(1),Q(0))

H = np.array([[1,1],[1,-1]],int)
I = np.eye(2,dtype=int)
J = np.array([[0,-1],[1,0]],int)


def tensor(items):
    out = np.ones((1,1),int)

    for x in items:
        out = np.kron(out,x)

    return out


def gate(g,den=1):
    return np.asarray(g,int),den


def h_layer(n,sites):
    return gate(
        tensor(H if q in sites else I for q in range(n)),
        2**len(sites)
    )


def permutation(n,fn):
    G = np.zeros((2**n,2**n),int)

    for x in range(2**n):
        G[fn(x),x] = 1

    return gate(G)


def projector(d,x):
    r = np.zeros((d,d),int)
    r[x,x] = 1

    return r


def grover():
    n = 2
    d = 4

    hh = h_layer(n,(0,1))

    D = gate(np.diag([1,-1,-1,-1]))

    ensemble = []

    for mark in range(d):

        O = gate(np.diag([
            -1 if j==mark else 1
            for j in range(d)
        ]))

        ensemble.append((
            [hh,O,hh,D,hh],
            projector(d,0),
            projector(d,mark)
        ))

    return n,ensemble


def bv():
    n = 3
    d = 8

    ensemble = []

    for secret in range(4):

        O = permutation(
            n,
            lambda x:x^(((x>>1)&secret).bit_count()%2)
        )

        effect = (
            projector(d,2*secret)
            + projector(d,2*secret+1)
        )

        ensemble.append((
            [h_layer(n,(0,1,2)),O,h_layer(n,(0,1))],
            projector(d,1),
            effect
        ))

    return n,ensemble


def deutsch_jozsa():
    n = 3
    d = 8

    ensemble = []

    supports = [
        (),(0,1,2,3)
    ]+list(combinations(range(4),2))

    for support in supports:

        O = permutation(
            n,
            lambda x:x^int((x>>1) in support)
        )

        constant = len(support) in (0,4)

        effect = (
            projector(d,0)+projector(d,1)
        )

        if not constant:
            effect = np.eye(d,dtype=int)-effect

        ensemble.append((
            [h_layer(n,(0,1,2)),O,h_layer(n,(0,1))],
            projector(d,1),
            effect
        ))

    return n,ensemble


def dj_balanced_classes():
    n,ens = deutsch_jozsa()

    # Equal total weight for constant and balanced classes.
    return n,ens[:2]*3+ens[2:]


def ghz():
    n = 3
    d = 8

    g = [h_layer(n,(0,))]

    for q in (0,1):
        g.append(
            permutation(
                n,
                lambda x,q=q:
                    x^((1<<(1-q)) if x&(1<<(2-q)) else 0)
            )
        )

    ensemble = []

    for bit in (0,1):

        v = np.zeros(d,int)
        v[0] = 1
        v[-1] = (-1)**bit

        effect = (
            np.outer(v,v).astype(object)*Q(1,2)
        )

        ensemble.append((
            g,
            projector(d,4*bit),
            effect
        ))

    return n,ensemble


def unit_phase(c,s):
    h = hypot(c,s)

    if h == 0:
        return ZERO

    c,s = c/h,s/h

    sign = 1 if c>=0 else -1

    t = Q(
        sign*s/(1+sign*c)
    ).limit_denominator(1<<18)

    return (
        sign*(1-t*t)/(1+t*t),
        sign*2*t/(1+t*t)
    )


def prepare(n,ensemble,ab,lam,exact=False):

    typ = object if exact else float
    Qcast = Q if exact else float

    a,b = map(Qcast,ab)
    l = Qcast(lam)
    half = Qcast(Q(1,2))

    assert ab[0]**2+ab[1]**2==1
    assert 0<=lam<=1

    B = len(ensemble)
    L = len(ensemble[0][0])
    d = 2**n

    gate_arrays = []
    denoms = []

    for t in range(L):

        ds = {
            entry[0][t][1]
            for entry in ensemble
        }

        assert len(ds)==1

        gate_arrays.append(
            np.array([
                entry[0][t][0]
                for entry in ensemble
            ],dtype=typ)
        )

        denoms.append(Qcast(ds.pop()))

    rho0 = np.array([
        entry[1] for entry in ensemble
    ],dtype=typ)

    effects = np.array([
        entry[2] for entry in ensemble
    ],dtype=typ)

    Jq = [
        tensor(
            J if j==q else I
            for j in range(n)
        ).astype(typ)
        for q in range(n)
    ]

    damp = []

    for j in range(n):

        bits = (
            np.arange(d)>>(n-1-j)
        )&1

        u = np.array([
            a if bit else Qcast(1)
            for bit in bits
        ],dtype=typ)

        fac = np.outer(u,u)

        fac *= np.array([
            [
                l if x!=y else Qcast(1)
                for y in bits
            ]
            for x in bits
        ],dtype=typ)

        z = np.flatnonzero(bits==0)
        o = np.flatnonzero(bits==1)

        damp.append((fac,z,o,b*b))

    def noise(rho):

        for fac,z,o,gamma in damp:

            r = rho*fac

            r[:,z[:,None],z] += (
                gamma*rho[:,o[:,None],o]
            )

            rho = r

        return rho

    def rotation(rho,q,phase):

        if phase==ZERO:
            return rho

        c,s = map(Qcast,phase)

        j = Jq[q]

        jr = j@rho
        rj = rho@j.T

        return half*(
            (1+c)*rho
            +(1-c)*(jr@j.T)
            +s*(jr+rj)
        )

    def states(ph,initial=None):

        rho = (
            rho0.copy()
            if initial is None
            else initial.copy()
        )

        for t,(G,den) in enumerate(
            zip(gate_arrays,denoms)
        ):

            rho = (
                G@rho@G.transpose(0,2,1)
            )/den

            rho = noise(rho)

            for q,p in enumerate(ph[t]):
                rho = rotation(rho,q,p)

        return rho

    def scores(ph):
        rho = states(ph)

        return np.sum(
            effects*rho,axis=(1,2)
        )

    def score(ph):
        return sum(scores(ph))/Qcast(B)

    return score,scores,states,L


def optimize(n,ensemble,ab,lam,max_sweeps=60):

    score,_,_,L = prepare(
        n,ensemble,ab,lam
    )

    ph = [[ZERO]*n for _ in range(L)]

    prev = score(ph)

    for sweep in range(1,max_sweeps+1):

        for t in range(L):

            for q in range(n):

                old = ph[t][q]

                def evaluate(c,s):
                    ph[t][q] = (c,s)
                    return score(ph)

                old_score = evaluate(*old)

                a = evaluate(1,0)-evaluate(-1,0)
                b = evaluate(0,1)-evaluate(0,-1)

                cand = unit_phase(a,b)

                if evaluate(*cand)<=old_score+1e-14:
                    ph[t][q] = old

        f = score(ph)

        if f-prev<1e-12:
            break

        prev = f

    return ph,sweep


def ideal_success(n,ensemble):

    s,_,_,L = prepare(
        n,ensemble,ZERO,Q(1),True
    )

    assert s(
        [[ZERO]*n for _ in range(L)]
    )==1


def process_fidelity(n,ensemble,ab,lam,ph):

    d = 2**n
    vals = []

    for G,_,_ in ensemble:

        U = np.eye(d)

        for g,den in G:
            U = (g@U)/np.sqrt(den)

        tasks = []

        # Full channel trace overlap on the matrix-unit
        # basis, not merely algorithm success probability.

        for i,j in product(range(d),repeat=2):

            e = np.zeros((d,d))
            e[i,j] = 1

            target = np.outer(
                U[:,i],U[:,j]
            )

            tasks.append((G,e,target))

        _,scores,_,_ = prepare(
            n,tasks,ab,lam
        )

        vals.append(
            sum(scores(ph))/d**2
        )

    return sum(vals)/len(vals)


def floor(x):

    d = 1<<60

    return Q(
        (x*d).numerator//(x*d).denominator,
        d
    )


def run(name,builder,ab,lam,delta,expect):

    start = perf_counter()

    n,ens = builder()

    ideal_success(n,ens)

    score,scores,_,L = prepare(
        n,ens,ab,lam,True
    )

    numeric,_,_,_ = prepare(
        n,ens,ab,lam
    )

    base = [[ZERO]*n for _ in range(L)]

    ph,sweeps = optimize(
        n,ens,ab,lam
    )

    f0 = score(base)
    f1 = score(ph)

    if f1<f0:
        ph,f1 = base,f0

    gain = f1-f0

    # Each qubit and layer:
    # relaxation isometry chord <= delta
    # Z-error probability drift <= delta
    #
    # Compare two fixed correction schedules.

    robust = gain-4*n*L*delta

    assert 0<=f0<=f1<=1

    assert abs(
        float(f1)-numeric(ph)
    )<1e-12

    assert all(
        0<=x<=1 for x in scores(ph)
    )

    assert all(
        c*c+s*s==1
        for row in ph
        for c,s in row
    )

    if expect=="gain":
        assert gain>0 and robust>0

    if expect=="zero":
        assert gain==0

    individual = [
        a-b
        for a,b in zip(scores(ph),scores(base))
    ]

    worst = min(individual)

    if name in ("grover_moderate","bv_moderate"):
        assert worst-4*n*L*delta>0

    fproc0 = process_fidelity(
        n,ens,ab,lam,base
    )

    fproc1 = process_fidelity(
        n,ens,ab,lam,ph
    )

    out = {
        "qubits": n,
        "layers": L,
        "instances": len(ens),

        "one_shared_schedule_across_all_instances": True,

        "same_correction_slots": n*L,

        "amplitude_damping_probability":
            str(ab[1]**2),

        "dephasing_factor":
            str(lam),

        "local_baseline_success":
            float(f0),

        "task_aware_success":
            float(f1),

        "success_improvement":
            float(gain),

        "success_improvement_exact_lower":
            str(floor(gain)),

        "robust_improvement_lower":
            float(robust),

        "robust_improvement_exact_lower":
            str(floor(robust)),

        "robust_advantage_certified":
            robust>0,

        "worst_instance_improvement":
            float(worst),

        "worst_instance_robust_gain_certified":
            worst-4*n*L*delta>0,

        "mean_process_fidelity_baseline":
            float(fproc0),

        "mean_process_fidelity_task_aware":
            float(fproc1),

        "per_instance_baseline": [
            float(x) for x in scores(base)
        ],

        "per_instance_task_aware": [
            float(x) for x in scores(ph)
        ],

        "numeric_exact_crosscheck": True,

        "sweeps": sweeps
    }

    print(name,out,flush=True)

    sched = [
        [[str(c),str(s)] for c,s in row]
        for row in ph
    ]

    return out,perf_counter()-start,sched


if __name__=="__main__":

    moderate = (Q(24,25),Q(7,25))
    weak = (Q(399,401),Q(40,401))

    r = Q(1,10**6)

    cases = [
        (
            "grover_moderate",
            grover,moderate,Q(4,5),r,"gain"
        ),
        (
            "bv_moderate",
            bv,moderate,Q(4,5),r,"gain"
        ),
        (
            "dj_uniform_functions",
            deutsch_jozsa,moderate,Q(4,5),r,"gain"
        ),
        (
            "dj_balanced_classes",
            dj_balanced_classes,
            moderate,Q(4,5),r,"gain"
        ),
        (
            "ghz_moderate",
            ghz,moderate,Q(4,5),r,"observe"
        ),
        (
            "grover_weak",
            grover,weak,Q(19,20),r,"observe"
        ),
        (
            "bv_weak",
            bv,weak,Q(19,20),r,"gain"
        ),
        (
            "grover_noiseless",
            grover,ZERO,Q(1),Q(0),"zero"
        ),
        (
            "bv_noiseless",
            bv,ZERO,Q(1),Q(0),"zero"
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
        "checkpoint": "QN029",
        "status": "PASS",
        "exact_task_scores": True,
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
        "PASS: QN029 — Algorithm-aware benchmark"
    )
