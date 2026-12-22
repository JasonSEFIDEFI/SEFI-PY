from fractions import Fraction as Q
from pathlib import Path
from math import lcm
import importlib.util
import json
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
DEN = 1<<60


def load(k):
    p = ROOT/k/"verify.py"
    spec = importlib.util.spec_from_file_location(k,p)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def data(k,name="verification.json"):
    return json.loads((ROOT/k/name).read_text())


def floor(x):
    return Q(
        (x*DEN).numerator//(x*DEN).denominator,
        DEN
    )


def assert_lower(value,x):
    assert Q(value)==floor(x),(
        value,str(floor(x))
    )


def close(value,x):
    assert abs(float(value)-float(x))<=2e-12


def decode(raw,n,L):
    assert len(raw)==L

    out = []

    for row in raw:
        assert len(row)==n

        v = [tuple(map(Q,p)) for p in row]

        assert all(
            len(p)==2
            and p[0]**2+p[1]**2==1
            for p in v
        )

        out.append(v)

    return out


def sequence(m):
    A,B,C = m.A,m.B,m.C

    return [
        m.local("X",1,A),
        m.local("Y",1,B),
        m.CX01,
        m.local("Z",1,B),
        m.local("X",1,C),
        m.local("Y",0,A),
        m.CX01,
        m.local("Z",1,C)
    ]


def audit26(m):

    r = data("QN026")["results"]
    s = data("QN026","phase_schedules.json")

    w = (Q(4,5),Q(7,100),Q(7,100),Q(3,50))

    strong = (Q(7,10),Q(1,10),Q(1,10),Q(1,10))

    weak = (Q(97,100),Q(1,100),Q(1,100),Q(1,100))

    ind = (Q(81,100),Q(9,100),Q(9,100),Q(1,100))

    seq = sequence(m)
    z = Q(0)
    rad = Q(1,10**6)

    cases = {
        "correlated_8": (seq,w,rad),
        "correlated_16": (seq*2,w,rad),
        "strong_8": (seq,strong,rad),
        "weak_8": (seq,weak,Q(1,10**9)),
        "independent_8": (seq,ind,rad),

        "short_kraus_check": (
            [
                m.local("Y",0,m.A),
                m.CX01,
                m.local("X",1,m.B)
            ],
            w,z
        ),

        "excessive_uncertainty_control": (
            seq,w,Q(1,100)
        ),

        "commuting_control": (
            [
                m.local("Z",0,m.A),
                m.local("Z",1,m.B)
            ]*3,
            w,z
        ),

        "unitary_control": (
            seq,(Q(1),z,z,z),z
        )
    }

    assert set(r)==set(s)==set(cases)

    for name,(gs,w,rad) in cases.items():

        x = r[name]
        L = len(gs)

        p = decode(s[name],2,L)
        b = [[m.ZERO]*2 for _ in gs]

        d = m.diagonal_noise(w)

        f0 = m.exact_fidelity(gs,d,b)
        f1 = m.exact_fidelity(gs,d,p)

        gain = f1-f0
        robust = gain-6*L*rad

        close(x["local_baseline"],f0)
        close(x["circuit_aware"],f1)

        assert_lower(
            x["exact_improvement_lower"],gain
        )

        assert_lower(
            x["robust_improvement_lower_exact"],robust
        )

        assert (
            x["robust_advantage_certified"]==(robust>0)
        )

        assert (
            Q(x["per_layer_probability_TV_radius"])==rad
        )

        assert (
            Q(x["each_local_phase_chord_radius"])==rad
        )

        assert (
            Q(x["local_optimal_entanglement_fidelity"])==w[0]
        )

        close(m.liouville_check(gs,w,p),f1)

        if name in (
            "correlated_8",
            "correlated_16",
            "strong_8",
            "weak_8",
            "independent_8"
        ):
            assert robust>0

        if name in (
            "commuting_control","unitary_control"
        ):
            assert gain==0

        if name=="excessive_uncertainty_control":
            assert gain>0 and robust<=0

    return len(cases)


def audit27(m):

    r = data("QN027")["results"]
    s = data("QN027","phase_schedules.json")

    w = (Q(4,5),Q(7,100),Q(7,100),Q(3,50))

    weak = (Q(97,100),Q(1,100),Q(1,100),Q(1,100))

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
    )*2

    no = (m.ZERO,m.ZERO)

    z = Q(0)
    rad = Q(1,10**7)
    seq = sequence(m.m)

    cases = {
        "mixed_8": (
            seq,w,moderate,rad
        ),

        "mixed_16": (
            seq*2,w,moderate,rad
        ),

        "strong_relaxation": (
            seq,w,strong,rad
        ),

        "weak_mixed": (
            seq,weak,light,Q(1,10**10)
        ),

        "relaxation_only": (
            seq,(Q(1),z,z,z),moderate,rad
        ),

        "dephasing_only": (
            seq,w,no,rad
        ),

        "commuting_control": (
            [
                m.m.local("Z",0,m.A),
                m.m.local("Z",1,m.B)
            ]*3,
            w,moderate,z
        ),

        "uncertainty_control": (
            seq,w,moderate,Q(1,100)
        )
    }

    assert set(r)==set(s)==set(cases)

    for name,(gs,w,ab,rad) in cases.items():

        x = r[name]
        L = len(gs)

        p = decode(s[name]["actual"],2,L)
        q = decode(s[name]["twirled"],2,L)
        b = [[m.ZERO]*2 for _ in gs]

        N = m.noise(w,ab)
        D = np.diag(np.diag(N))

        f0 = m.exact_fidelity(gs,N,b)
        f1 = m.exact_fidelity(gs,N,p)

        fq = m.exact_fidelity(gs,N,q)
        pred = m.exact_fidelity(gs,D,q)

        g = f1-f0
        gt = f1-fq

        robust = g-8*L*rad
        rt = gt-10*L*rad

        close(x["local_baseline"],f0)
        close(x["circuit_aware"],f1)

        close(
            x["twirled_schedule_actual_fidelity"],fq
        )

        close(
            x["twirled_schedule_predicted_fidelity"],pred
        )

        assert_lower(
            x["exact_improvement_lower"],g
        )

        assert_lower(
            x["robust_improvement_lower_exact"],robust
        )

        assert_lower(
            x["twirled_schedule_advantage_exact_lower"],gt
        )

        assert_lower(
            x["robust_twirl_advantage_exact_lower"],rt
        )

        assert (
            Q(x["one_layer_optimum_over_product_CPTP"])
            ==m.local_certificate(w,ab,N)
        )

        assert all(
            Q(x[k])==rad
            for k in [
                "probability_TV_radius",
                "each_relaxation_isometry_chord_radius",
                "each_phase_chord_radius"
            ]
        )

        close(m.liouville_check(gs,w,ab,p),f1)

        if name in (
            "mixed_8",
            "mixed_16",
            "strong_relaxation",
            "weak_mixed"
        ):
            assert robust>0

        if name=="mixed_16":
            assert rt>0

        if name=="commuting_control":
            assert g==0

        if name=="uncertainty_control":
            assert robust<=0

    return len(cases)


def matrix_transfer(n,q,f):

    # Alternative exact evaluation using integer
    # matrix exponentiation rather than sequential
    # transfer-message updates.

    d = lcm(*(x.denominator for x in f))

    a,b = [int(x*d) for x in f]

    h,k = q.numerator,q.denominator

    T = np.array([
        [a*h,a*(k-h)],
        [b*(k-h),b*h]
    ],dtype=object)

    v = np.array([a,b],dtype=object)

    power = n-1

    while power:

        if power&1:
            v = T@v

        power //= 2

        if power:
            T = T@T

    return Q(
        sum(v),
        2*d**n*k**(n-1)
    )


def audit28():

    r = data("QN028")["cases"]

    q = Q(999999,1000000)
    lo = Q(99999,100000)

    cs = (Q(3,5),Q(4,5))
    ab = (Q(39999,40001),Q(400,40001))

    cases = {
        "dense_3": (3,q,lo,cs,ab),

        "persistent_16": (16,q,lo,cs,ab),

        "persistent_64": (64,q,lo,cs,ab),

        "persistent_1024": (1024,q,lo,cs,ab),

        "persistent_4096": (4096,q,lo,cs,ab),

        "moderate_persistence_64": (
            64,Q(9,10),Q(89,100),cs,ab
        ),

        "common_mode_4096": (
            4096,Q(1),lo,cs,ab
        ),

        "independent_control": (
            64,Q(1,2),Q(1,2),cs,ab
        ),

        "no_noise_control": (
            64,q,lo,
            (Q(1),Q(0)),
            (Q(1),Q(0))
        )
    }

    assert set(r)==set(cases)

    for name,(n,q,lo,cs,ab) in cases.items():

        x = r[name]

        c,s = cs
        a,b = ab

        f0 = (1+a*a+2*a*c)/4

        fmax = (1+a)**2/4

        base = f0**n

        upper = (
            fmax**n+(2*f0-fmax)**n
        )/2

        if q==Q(1,2):
            upper = base

        def pair(p):

            u,v = p

            assert u*u+v*v==1

            return (
                (1+a*a+2*a*(c*u-s*v))/4,
                (1+a*a+2*a*(c*u+s*v))/4
            )

        menu = [
            (Q(1),Q(0)),
            (c,-s),
            (c,s),
            (Q(12,13),Q(-5,13)),
            (Q(12,13),Q(5,13))
        ]

        p = tuple(map(Q,x["selected_phase"]))

        assert p in menu

        f = matrix_transfer(n,q,pair(p))

        assert f == max(
            matrix_transfer(n,q,pair(v))
            for v in menu
        )

        if p==(Q(1),Q(0)):
            rg = Q(0)

        else:
            rg = (
                lo**(n-1)
                *sum(z**n for z in pair(p))/2
                -base
            )

        assert base<=f<=upper

        assert_lower(
            x["fidelity_lower_exact"],f
        )

        assert (
            Q(x["product_CPTP_optimum_upper_exact"])
            ==-floor(-upper)
        )

        assert (
            Q(x["relative_optimality_gap_upper_exact"])
            ==-floor(-(upper-f)/upper)
        )

        assert_lower(
            x["robust_gain_lower_exact"],rg
        )

        assert x["qubits"]==n

        assert Q(x["markov_persistence"])==q

        assert Q(x["persistence_lower_bound"])==lo

        if name=="persistent_4096":
            assert (upper-f)/upper<Q(1,200)
            assert rg>0

        if name in (
            "independent_control","no_noise_control"
        ):
            assert f==base

    return len(cases)


def audit29(m):

    r = data("QN029")["results"]
    s = data("QN029","phase_schedules.json")

    mod = (Q(24,25),Q(7,25))
    weak = (Q(399,401),Q(40,401))

    z = Q(0)
    rad = Q(1,10**6)

    cases = {
        "grover_moderate": (
            m.grover,mod,Q(4,5),rad
        ),

        "bv_moderate": (
            m.bv,mod,Q(4,5),rad
        ),

        "dj_uniform_functions": (
            m.deutsch_jozsa,mod,Q(4,5),rad
        ),

        "dj_balanced_classes": (
            m.dj_balanced_classes,mod,Q(4,5),rad
        ),

        "ghz_moderate": (
            m.ghz,mod,Q(4,5),rad
        ),

        "grover_weak": (
            m.grover,weak,Q(19,20),rad
        ),

        "bv_weak": (
            m.bv,weak,Q(19,20),rad
        ),

        "grover_noiseless": (
            m.grover,m.ZERO,Q(1),z
        ),

        "bv_noiseless": (
            m.bv,m.ZERO,Q(1),z
        )
    }

    assert set(r)==set(s)==set(cases)

    for name,(builder,ab,lam,rad) in cases.items():

        x = r[name]

        n,ens = builder()

        score,scores,_,L = m.prepare(
            n,ens,ab,lam,True
        )

        p = decode(s[name],n,L)

        b = [[m.ZERO]*n for _ in range(L)]

        f0 = score(b)
        f1 = score(p)

        g = f1-f0

        robust = g-4*n*L*rad

        worst = min(
            a-b
            for a,b in zip(scores(p),scores(b))
        )

        close(x["local_baseline_success"],f0)

        close(x["task_aware_success"],f1)

        assert_lower(
            x["success_improvement_exact_lower"],g
        )

        assert_lower(
            x["robust_improvement_exact_lower"],robust
        )

        assert (
            x["worst_instance_robust_gain_certified"]
            ==(worst-4*n*L*rad>0)
        )

        close(
            x["mean_process_fidelity_baseline"],
            m.process_fidelity(n,ens,ab,lam,b)
        )

        close(
            x["mean_process_fidelity_task_aware"],
            m.process_fidelity(n,ens,ab,lam,p)
        )

        if name in (
            "grover_moderate",
            "bv_moderate",
            "bv_weak"
        ):
            assert worst-4*n*L*rad>0

        if name.startswith("dj_"):
            assert robust>0

        if name.endswith("noiseless"):
            assert f0==f1==1

    return len(cases)


if __name__=="__main__":

    checks = {}

    for k,fn in [
        ("QN026",audit26),
        ("QN027",audit27),
        ("QN028",None),
        ("QN029",audit29)
    ]:

        assert data(k)["status"]=="PASS"

        checks[k] = (
            audit28()
            if fn is None
            else fn(load(k))
        )

        print(
            k,
            "PASS: fixed-certificate audit",
            checks[k],
            "cases",
            flush=True
        )

    report = {
        "checkpoint": "QN030",
        "status": "PASS",
        "cases_audited": checks,
        "total_cases": sum(checks.values()),
        "optimizer_rerun": False,
        "independent_transfer_powering": True,
        "unrestricted_joint_recovery_claim": False,
        "physical_validation_claim": False
    }

    Path("verification.json").write_text(
        json.dumps(report,indent=2)+"\n"
    )

    print(json.dumps(report,indent=2))

    print(
        "PASS: QN030 — Fixed-certificate milestone audit"
    )
