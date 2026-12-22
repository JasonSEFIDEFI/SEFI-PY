from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from time import perf_counter
import importlib.util
import json
import numpy as np

source = (
    Path(__file__).resolve().parents[1]
    / "QN026" / "verify.py"
)

spec = importlib.util.spec_from_file_location(
    "qn026",source
)

m = importlib.util.module_from_spec(spec)
spec.loader.exec_module(m)

A,B,C,ZERO = m.A,m.B,m.C,m.ZERO


def amp(cs):
    a,b = cs

    assert a >= 0 and b >= 0
    assert a*a+b*b == 1

    return np.array([
        [1,0,0,0],
        [0,a,0,0],
        [0,0,a,0],
        [b*b,0,0,a*a]
    ],dtype=object)


def noise(w,ab):
    return (
        np.kron(amp(ab[0]),amp(ab[1]))
        @ np.diag(m.diagonal_noise(w))
    )


def rotation(ph):
    return np.kron(
        m.rot("Z",ph[0]),
        m.rot("Z",ph[1])
    )


def exact_fidelity(gs,N,ph):
    tn,td = m.compose(gs)

    mn,md = m.compose(
        N@rotation(p)@g
        for g,p in zip(gs,ph)
    )

    return Q(sum((tn*mn).flat),16*td*md)


def optimize(gs,N,max_sweeps=200):
    gs = [np.asarray(g,float) for g in gs]
    N = np.asarray(N,float)

    n = len(gs)
    target = np.eye(16)

    for g in gs:
        target = g@target

    def layer(i,p):
        r = np.kron(
            np.asarray(m.rot("Z",p[0]),float),
            np.asarray(m.rot("Z",p[1]),float)
        )

        return N@r@gs[i]

    def score(M):
        return float(np.sum(target*M)/16)

    ph = [[ZERO,ZERO] for _ in gs]
    layers = [
        layer(i,p) for i,p in enumerate(ph)
    ]

    prev = -1.0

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

                cand = m.unit_phase(a,b)

                if (
                    evaluate(*cand)
                    > evaluate(*ph[i][q])+1e-15
                ):
                    assert cand[0]**2+cand[1]**2 == 1
                    ph[i][q] = cand

            layers[i] = layer(i,ph[i])
            prefix = layers[i]@prefix

        f = score(prefix)

        if f-prev < 1e-13:
            break

        prev = f

    return ph,sweep


def local_certificate(w,ab,N):

    # A product CPTP recovery has each diagonal
    # Bloch entry in [-1,1].
    #
    # Increase the Z diagonal entries to 1.
    # Then maximize the bilinear objective over
    # the four corners of [-2,2] x [-2,2].

    a,c = ab[0][0],ab[1][0]

    signs = [
        (1,1),
        (-1,1),
        (1,-1),
        (-1,-1)
    ]

    vals = []

    for x,y in product(
        (Q(2),Q(-2)),repeat=2
    ):
        vals.append(
            sum(
                wj
                *(1+a*a+s*a*x)
                *(1+c*c+t*c*y)/16
                for wj,(s,t) in zip(w,signs)
            )
        )

    f = Q(sum(np.diag(N)),16)

    assert vals[0] == f
    assert max(vals) == f

    return f


def liouville_check(gs,w,ab,ph):

    def S(U):
        return np.kron(U.conj(),U)

    def Ks(cs):
        a,b = map(float,cs)

        return [
            np.diag([1,a]),
            np.array([[0,b],[0,0]])
        ]

    for cs in ab:
        assert np.allclose(
            sum(k.conj().T@k for k in Ks(cs)),
            np.eye(2),
            atol=1e-14
        )

    damping = sum(
        S(np.kron(k,l))
        for k in Ks(ab[0])
        for l in Ks(ab[1])
    )

    phase_noise = sum(
        float(wj)*S(Ej)
        for wj,Ej in zip(
            w,[m.P[0],m.P[12],m.P[3],m.P[15]]
        )
    )

    N = damping@phase_noise

    T = np.eye(16,dtype=complex)
    M = T.copy()

    for g,v in zip(gs,ph):
        G = S(m.unitary_for(g))

        R = S(
            m.local_u("Z",0,v[0]) @
            m.local_u("Z",1,v[1])
        )

        T = G@T
        M = N@R@G@M

    f = np.trace(T.conj().T@M)/16

    assert abs(f.imag) < 1e-12

    return float(f.real)


def run(name,gs,w,ab,delta,eps,eta,expect):
    start = perf_counter()

    assert w[0]-delta > Q(1,2)

    N = noise(w,ab)
    D = np.diag(np.diag(N))

    local_opt = local_certificate(w,ab,N)

    assert local_opt == Q(sum(np.diag(D)),16)
    assert np.array_equal(N[0,:],m.E[0,:])

    nonunital = any(
        N[i,0]!=0 for i in range(1,16)
    )

    base = [[ZERO,ZERO] for _ in gs]

    f0 = exact_fidelity(gs,N,base)
    f0_twirl = exact_fidelity(gs,D,base)

    p,sweeps = optimize(gs,N)
    q,twirl_sweeps = optimize(gs,D)

    f1 = exact_fidelity(gs,N,p)
    fq = exact_fidelity(gs,N,q)
    pred = exact_fidelity(gs,D,q)

    # Keep the strongest feasible schedule.
    if fq > f1:
        p,f1 = q,fq

    if f0 > f1:
        p,f1 = base,f0

    gain = f1-f0

    robust = gain-len(gs)*(
        2*delta+4*eps+2*eta
    )

    gtw = f1-fq

    robust_twirl = gtw-len(gs)*(
        2*delta+4*eps+4*eta
    )

    assert Q(0)<=f0<=f1<=1
    assert 0<=fq<=1

    assert abs(
        liouville_check(gs,w,ab,p)-float(f1)
    ) < 1e-12

    assert abs(
        liouville_check(gs,w,ab,base)-float(f0)
    ) < 1e-12

    assert abs(
        liouville_check(gs,w,ab,q)-float(fq)
    ) < 1e-12

    if expect == "improve":
        assert gain>0 and robust>0 and nonunital

    if expect == "zero":
        assert gain == 0

    if expect == "uncertain":
        assert gain>0 and robust<=0

    if expect == "dephasing":
        assert not nonunital
        assert np.array_equal(N,D)

    if name == "mixed_16":
        assert robust_twirl > 0
        assert f0 != f0_twirl

    out = {
        "gates": len(gs),
        "correction_slots_each": 2*len(gs),
        "nonunital": nonunital,

        "amplitude_damping_probabilities": [
            str(v[1]**2) for v in ab
        ],

        "one_layer_optimum_over_product_CPTP":
            str(local_opt),

        "same_diagonal_as_pauli_twirl": True,

        "ideal_output_entangled_on_00":
            m.reduced_purity(gs)<1,

        "local_baseline": float(f0),
        "twirled_model_baseline": float(f0_twirl),
        "circuit_aware": float(f1),
        "improvement": float(gain),

        "exact_improvement_lower":
            str(m.floor_bound(gain)),

        "twirled_schedule_predicted_fidelity":
            float(pred),

        "twirled_schedule_actual_fidelity":
            float(fq),

        "actual_model_advantage_over_twirled_schedule":
            float(gtw),

        "twirled_schedule_advantage_exact_lower":
            str(m.floor_bound(gtw)),

        "robust_twirl_advantage_lower":
            float(robust_twirl),

        "robust_twirl_advantage_exact_lower":
            str(m.floor_bound(robust_twirl)),

        "probability_TV_radius": str(delta),

        "each_relaxation_isometry_chord_radius":
            str(eps),

        "each_phase_chord_radius": str(eta),

        "robust_improvement_lower":
            float(robust),

        "robust_improvement_lower_exact":
            str(m.floor_bound(robust)),

        "robust_advantage_certified": robust>0,

        "sweeps": sweeps,
        "twirl_sweeps": twirl_sweeps,

        "independent_liouville_crosscheck": True
    }

    print(name,out,flush=True)

    schedules = {
        k: [
            [[str(c),str(s)] for c,s in v]
            for v in ph
        ]
        for k,ph in [
            ("actual",p),
            ("twirled",q)
        ]
    }

    return out,perf_counter()-start,schedules


if __name__ == "__main__":

    seq = [
        m.local("X",1,A),
        m.local("Y",1,B),
        m.CX01,
        m.local("Z",1,B),
        m.local("X",1,C),
        m.local("Y",0,A),
        m.CX01,
        m.local("Z",1,C)
    ]

    w = (
        Q(4,5),Q(7,100),Q(7,100),Q(3,50)
    )

    weak = (
        Q(97,100),Q(1,100),Q(1,100),Q(1,100)
    )

    strong = (
        (Q(12,13),Q(5,13)),
        (Q(24,25),Q(7,25))
    )

    moderate = (
        (Q(24,25),Q(7,25)),
        (Q(40,41),Q(9,41))
    )

    light = (
        (Q(399,401),Q(40,401)),
        (Q(399,401),Q(40,401))
    )

    no_relax = (ZERO,ZERO)

    r = Q(1,10**7)
    z = Q(0)

    cases = [
        (
            "mixed_8",
            seq,w,moderate,r,r,r,"improve"
        ),
        (
            "mixed_16",
            seq*2,w,moderate,r,r,r,"improve"
        ),
        (
            "strong_relaxation",
            seq,w,strong,r,r,r,"improve"
        ),
        (
            "weak_mixed",
            seq,weak,light,
            Q(1,10**10),
            Q(1,10**10),
            Q(1,10**10),
            "improve"
        ),
        (
            "relaxation_only",
            seq,(Q(1),z,z,z),
            moderate,r,r,r,"observe"
        ),
        (
            "dephasing_only",
            seq,w,no_relax,r,r,r,"dephasing"
        ),
        (
            "commuting_control",
            [m.local("Z",0,A),m.local("Z",1,B)]*3,
            w,moderate,z,z,z,"zero"
        ),
        (
            "uncertainty_control",
            seq,w,moderate,
            Q(1,100),Q(1,100),Q(1,100),
            "uncertain"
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
        "checkpoint": "QN027",
        "status": "PASS",
        "exact_fidelity_evaluation": True,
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
        "PASS: QN027 — Nonunital circuit-aware quantum processing"
    )
