from pathlib import Path
from fractions import Fraction as Q
from time import perf_counter
import importlib.util
import json
import numpy as np
from scipy.optimize import minimize
import scipy

ROOT = Path(__file__).resolve().parent.parent

spec = importlib.util.spec_from_file_location(
    "qn029",
    ROOT/"QN029"/"verify.py"
)

m = importlib.util.module_from_spec(spec)
spec.loader.exec_module(m)

BUDGET = 80
DELTA = Q(1,10**6)


class Model:

    def __init__(self,n,ensemble,ab,lam):

        self.n = n
        self.L = len(ensemble[0][0])
        self.size = n*self.L

        self.rho = np.array([
            x[1] for x in ensemble
        ],float)

        self.effect = np.array([
            x[2] for x in ensemble
        ],float)/len(ensemble)

        self.gates = []

        for t in range(self.L):

            den = {
                x[0][t][1] for x in ensemble
            }

            assert len(den)==1

            self.gates.append(
                np.array([
                    x[0][t][0] for x in ensemble
                ],float)/np.sqrt(den.pop())
            )

        d = 2**n

        a,b = map(float,ab)
        l = float(lam)

        self.noise = []
        self.J = []

        for q in range(n):

            bits = (
                np.arange(d)>>(n-1-q)
            )&1

            u = np.where(bits,a,1.)

            fac = (
                np.outer(u,u)
                *np.where(
                    bits[:,None]==bits[None,:],
                    1.,l
                )
            )

            self.noise.append((
                fac,
                np.flatnonzero(bits==0),
                np.flatnonzero(bits==1),
                b*b
            ))

            self.J.append(
                m.tensor(
                    m.J if i==q else m.I
                    for i in range(n)
                ).astype(float)
            )

        self.ops = []

        for t in range(self.L):

            self.ops.append(("fixed",t))

            for q in range(n):
                self.ops.append(
                    ("control",t*n+q)
                )

    @staticmethod
    def dot(E,X):
        return float(np.sum(E*X))

    def fixed(self,X,t,adj=False):

        G = self.gates[t]
        GT = G.transpose(0,2,1)

        if not adj:

            X = G@X@GT

            for fac,z,o,gamma in self.noise:

                Y = fac*X

                Y[:,z[:,None],z] += (
                    gamma*X[:,o[:,None],o]
                )

                X = Y

            return X

        for fac,z,o,gamma in reversed(self.noise):

            Y = fac*X

            Y[:,o[:,None],o] += (
                gamma*X[:,z[:,None],z]
            )

            X = Y

        return GT@X@G

    def parts(self,X,i):

        j = self.J[i%self.n]

        jX = j@X

        jj = jX@j.T

        return (
            (X+jj)/2,
            (X-jj)/2,
            (jX+X@j.T)/2
        )

    def forward_op(self,X,op,x):

        kind,i = op

        if kind=="fixed":
            return self.fixed(X,i)

        A,B,C = self.parts(X,i)

        return (
            A+np.cos(x[i])*B+np.sin(x[i])*C
        )

    def adjoint_op(self,E,op,x):

        kind,i = op

        if kind=="fixed":
            return self.fixed(E,i,True)

        A,B,C = self.parts(E,i)

        return (
            A+np.cos(x[i])*B-np.sin(x[i])*C
        )

    def value(self,x):

        X = self.rho

        for op in self.ops:
            X = self.forward_op(X,op,x)

        return self.dot(self.effect,X)

    def value_gradient(self,x):

        states = [self.rho]

        for op in self.ops:
            states.append(
                self.forward_op(states[-1],op,x)
            )

        value = self.dot(
            self.effect,states[-1]
        )

        grad = np.zeros(self.size)

        E = self.effect

        for k in range(len(self.ops)-1,-1,-1):

            kind,i = self.ops[k]

            if kind=="control":

                _,B,C = self.parts(states[k],i)

                grad[i] = self.dot(
                    E,
                    -np.sin(x[i])*B
                    +np.cos(x[i])*C
                )

            E = self.adjoint_op(
                E,self.ops[k],x
            )

        return value,grad

    def coordinate_sweep(self,x):

        x = x.copy()

        tail = [None]*len(self.ops)

        E = self.effect

        for k in range(len(self.ops)-1,-1,-1):

            tail[k] = E

            E = self.adjoint_op(
                E,self.ops[k],x
            )

        X = self.rho

        for k,op in enumerate(self.ops):

            kind,i = op

            if kind=="fixed":

                X = self.fixed(X,i)

            else:

                A,B,C = self.parts(X,i)

                b = self.dot(tail[k],B)
                c = self.dot(tail[k],C)

                if np.hypot(b,c)>1e-15:

                    proposal = np.arctan2(c,b)

                    old = (
                        b*np.cos(x[i])
                        +c*np.sin(x[i])
                    )

                    if (
                        b*np.cos(proposal)
                        +c*np.sin(proposal)
                        >old+1e-15
                    ):
                        x[i] = proposal

                X = (
                    A
                    +np.cos(x[i])*B
                    +np.sin(x[i])*C
                )

        return x,self.dot(self.effect,X)


def schedule(x,n,L):

    return [
        [
            m.unit_phase(
                np.cos(x[t*n+q]),
                np.sin(x[t*n+q])
            )
            for q in range(n)
        ]
        for t in range(L)
    ]


def run_coordinate(model,x0):

    start = perf_counter()

    x = x0.copy()

    best = model.value(x)
    count = 0

    for _ in range(BUDGET):

        x1,f = model.coordinate_sweep(x)

        count += 1

        assert f>=best-1e-12

        if f-best<1e-13:

            if f>best:
                x,best = x1,f

            break

        x,best = x1,f

    return (
        x,best,count,
        perf_counter()-start
    )


class BudgetStop(Exception):
    pass


def run_gradient(model,x0):

    start = perf_counter()

    best = model.value(x0)

    xbest = x0.copy()
    count = 0

    def fun(x):

        nonlocal count,best,xbest

        if count>=BUDGET:
            raise BudgetStop

        f,g = model.value_gradient(x)

        count += 1

        if f>best:
            best,xbest = f,x.copy()

        return -f,-g

    try:

        minimize(
            fun,
            x0,
            method="L-BFGS-B",
            jac=True,
            options={
                "maxiter": BUDGET,
                "maxfun": BUDGET,
                "ftol": 1e-14,
                "gtol": 1e-10
            }
        )

    except BudgetStop:
        pass

    return (
        xbest,best,count,
        perf_counter()-start
    )


def bv4():

    n = 4
    d = 16

    ens = []

    for secret in range(8):

        o = m.permutation(
            n,
            lambda x:
                x^(((x>>1)&secret).bit_count()%2)
        )

        eff = (
            m.projector(d,2*secret)
            +m.projector(d,2*secret+1)
        )

        ens.append((
            [
                m.h_layer(n,tuple(range(n))),
                o,
                m.h_layer(n,(0,1,2))
            ],
            m.projector(d,1),
            eff
        ))

    return n,ens


def floor(x):

    d = 1<<60

    return Q(
        (x*d).numerator//(x*d).denominator,
        d
    )


def method(
    model,score,baseline,starts,runner
):

    records = []

    exact_best = baseline

    best_schedule = [
        [m.ZERO]*model.n
        for _ in range(model.L)
    ]

    for x0 in starts:

        x,val,count,sec = runner(
            model,x0
        )

        ph = schedule(
            x,model.n,model.L
        )

        exact = score(ph)

        assert abs(float(exact)-val)<1e-9

        assert 0<=exact<=1

        assert count<=BUDGET

        if exact>exact_best:

            exact_best = exact
            best_schedule = ph

        records.append({
            "success": float(exact),
            "paired_passes": count,
            "seconds": sec
        })

    gain = exact_best-baseline

    robust = (
        gain-4*model.n*model.L*DELTA
    )

    report = {
        "best_success":
            float(exact_best),

        "best_success_exact_lower":
            str(floor(exact_best)),

        "robust_gain_lower_exact":
            str(floor(robust)),

        "robust_gain_certified":
            robust>0,

        "per_start_success": [
            r["success"] for r in records
        ],

        "paired_passes_per_start": [
            r["paired_passes"] for r in records
        ],

        "total_paired_passes": sum(
            r["paired_passes"] for r in records
        )
    }

    return (
        report,
        exact_best,
        best_schedule,
        records
    )


def run(name,builder,ab,lam):

    n,ens = builder()

    model = Model(n,ens,ab,lam)

    score,_,_,L = m.prepare(
        n,ens,ab,lam,True
    )

    base = [
        [m.ZERO]*n for _ in range(L)
    ]

    baseline = score(base)

    assert abs(
        model.value(np.zeros(model.size))
        -float(baseline)
    )<1e-12

    rng = np.random.default_rng(31001)

    starts = [
        np.zeros(model.size),
        rng.uniform(-.35,.35,model.size),
        rng.uniform(-np.pi,np.pi,model.size)
    ]

    probe = starts[1]

    value,grad = model.value_gradient(probe)

    assert abs(
        value-model.value(probe)
    )<1e-12

    numeric,_,_,_ = m.prepare(
        n,ens,ab,lam
    )

    assert abs(
        value-numeric(schedule(probe,n,L))
    )<1e-9

    # Analytic gradient versus finite differences.

    h = 1e-5

    fd = []

    for j in range(model.size):

        v = np.zeros(model.size)
        v[j] = h

        fd.append(
            (
                model.value(probe+v)
                -model.value(probe-v)
            )/(2*h)
        )

    err = float(
        np.max(np.abs(grad-np.array(fd)))
    )

    assert err<1e-8

    a,fa,pa,ta = method(
        model,
        score,
        baseline,
        starts,
        run_coordinate
    )

    g,fg,pg,tg = method(
        model,
        score,
        baseline,
        starts,
        run_gradient
    )

    out = {
        "qubits": n,

        "oracle_instances_weighted": len(ens),

        "layers": L,

        "correction_slots": model.size,

        "starts": len(starts),

        "paired_pass_budget_per_start": BUDGET,

        "baseline_success": float(baseline),

        "amplitude_damping_probability":
            str(ab[1]**2),

        "dephasing_factor":
            str(lam),

        "gradient_max_finite_difference_error":
            err,

        "geometric_coordinate": a,

        "lbfgs_analytic_gradient": g,

        "geometric_minus_lbfgs_exact_lower":
            str(floor(fa-fg)),

        "geometric_minus_lbfgs":
            float(fa-fg),

        "exact_rational_evaluation": True,

        "global_schedule_optimum_certified":
            False
    }

    print(
        name,json.dumps(out),
        flush=True
    )

    schedule_out = {
        "geometric_coordinate": [
            [
                [str(c),str(s)]
                for c,s in row
            ]
            for row in pa
        ],

        "lbfgs_analytic_gradient": [
            [
                [str(c),str(s)]
                for c,s in row
            ]
            for row in pg
        ]
    }

    timing_out = {
        "coordinate": ta,
        "lbfgs": tg
    }

    return out,schedule_out,timing_out


if __name__=="__main__":

    mod = (Q(24,25),Q(7,25))

    weak = (Q(399,401),Q(40,401))

    cases = [
        (
            "grover_moderate",
            m.grover,mod,Q(4,5)
        ),

        (
            "bv_moderate",
            m.bv,mod,Q(4,5)
        ),

        (
            "dj_balanced",
            m.dj_balanced_classes,
            mod,Q(4,5)
        ),

        (
            "ghz_moderate",
            m.ghz,mod,Q(4,5)
        ),

        (
            "grover_weak",
            m.grover,weak,Q(19,20)
        ),

        (
            "bv4_moderate",
            bv4,mod,Q(4,5)
        ),

        (
            "grover_noiseless",
            m.grover,m.ZERO,Q(1)
        )
    ]

    results = {}
    schedules = {}
    timings = {}

    for name,*args in cases:

        (
            results[name],
            schedules[name],
            timings[name]
        ) = run(name,*args)

    assert (
        results["grover_noiseless"]
        ["baseline_success"]==1
    )

    report = {
        "checkpoint": "QN031",
        "status": "PASS",

        "numpy": np.__version__,
        "scipy": scipy.__version__,

        "equal_start_and_budget": True,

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

    print(
        "PASS: QN031 — Equal-budget geometric versus gradient benchmark"
    )
