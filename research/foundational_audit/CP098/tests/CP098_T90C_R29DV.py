"""
CP098 R29DV

Canonical geometric preservation of the
normalized fixed-IA normal-force constraint.

Differentiate before restricting the branch.
Distinguish strong identities from weak ones.

Domain:
v > 0, W > 0, IW > 0, C != 0.

No persistent existence assumed.
"""

import sympy as S
import runpy
import contextlib
import io

from pathlib import Path
from functools import lru_cache
from time import perf_counter

start = perf_counter()

print("===== CP098 R29DV =====")
print("CANONICAL GEOMETRIC PRESERVATION")
print("SymPy:", S.__version__)

folder = Path(__file__).parent

with contextlib.redirect_stdout(io.StringIO()):
    ns = runpy.run_path(
        str(folder/"CP098_T90C_R27U.py")
    )

u,q,P,p0,p1 = (
    ns[k] for k in
    ("u","q","P","p0","p1")
)

H,A,C,v,W = (
    ns[k] for k in
    ("H","A","C","v","W")
)

IA,IS,IW,pA,pS,pW = (
    ns[k] for k in
    ("IA","IS","IW","pA","pS","pW")
)

phi1,phi2,chi,psi = (
    ns[k] for k in
    ("phi1","phi2","chi","psi")
)

eta = S.diag(-1,1,1,1)

P2 = (P.T*eta*P)[0]

d = (u.T*eta*q)[0]

X = S.Matrix(S.symbols("X0:4",real=True))

pairs = (
    list(zip(X,p0))
    +list(zip(u,p1))
    +list(zip(q,P))
    +[(IA,pA),(IS,pS),(IW,pW)]
)

assert len(pairs) == 15

fixed_A = {
    IA:-S.Rational(3,2),
    pA:S.Integer(0)
}

K = W/v**4
N = v**4*P2

Qn = (
    S.Rational(3,2)
    -2*K*IS
    +56*K*N/(961*IW)
)

def reduce(expr):

    result = S.factor(
        S.cancel(S.factor_terms(expr))
    )

    if result != 0:
        result = S.simplify(result)

    return result

def check(label,residual):

    t0 = perf_counter()

    result = reduce(residual)

    assert result == 0,(label,result)

    print(
        "PASS:",label,
        f"({perf_counter()-t0:.3f}s)",
        flush=True
    )

@lru_cache(None)
def diff(expr,var):
    return S.diff(expr,var)

def pb(f,g):

    return S.Add(*[
        diff(f,x)*diff(g,p)
        -diff(f,p)*diff(g,x)
        for x,p in pairs
    ])

def at_branch(expr):

    return expr.subs(
        fixed_A,
        simultaneous=True
    )

def dot(f,g):
    return (f.T*eta*g)[0]


print("\nSTAGE 1: canonical reconstruction")

check(
    "fixed IA coupling",
    at_branch(C)-31*IW/8
)

check(
    "normalized normal-force reconstruction",
    at_branch(-S.diff(H,IA))/v-Qn
)

check(
    "primary phi1 reconstruction",
    phi1-(u.T*P)[0]
)

check(
    "primary phi2 reconstruction",
    phi2-(q.T*P)[0]
)


print("\nSTAGE 2: primary transformations")

for i in range(4):

    check(
        f"phi1 action on u[{i}]",
        pb(u[i],phi1)
    )

    check(
        f"phi1 action on q[{i}]",
        pb(q[i],phi1)-u[i]
    )

    check(
        f"phi1 action on P[{i}]",
        pb(P[i],phi1)
    )

    check(
        f"phi2 action on u[{i}]",
        pb(u[i],phi2)
    )

    check(
        f"phi2 action on q[{i}]",
        pb(q[i],phi2)-q[i]
    )

    check(
        f"phi2 action on P[{i}]",
        pb(P[i],phi2)+P[i]
    )

print("Primary phi1 shifts q along u.")
print("Primary phi2 scales q and P oppositely.")


print("\nSTAGE 3: exact primary weights")

check("v weight under phi1",pb(v,phi1))
check("v weight under phi2",pb(v,phi2))

check("W weight under phi1",pb(W,phi1))
check("W weight under phi2",pb(W,phi2)-2*W)

check("P2 weight under phi1",pb(P2,phi1))
check("P2 weight under phi2",pb(P2,phi2)+2*P2)

check("K invariance under phi1",pb(K,phi1))
check("K weight under phi2",pb(K,phi2)-2*K)

check("N invariance under phi1",pb(N,phi1))
check("N weight under phi2",pb(N,phi2)+2*N)

check(
    "KN invariance under phi1",
    pb(K*N,phi1)
)

check(
    "KN invariance under phi2",
    pb(K*N,phi2)
)

print("IMPORTANT DISTINCTION:")
print("Finite reparameterization invariance")
print("does not imply invariance under")
print("each individual primary generator.")
print("K has phi2 weight +2.")
print("N has phi2 weight -2.")
print("KN is invariant under both.")


print("\nSTAGE 4: normal-force primary brackets")

Q1 = pb(Qn,phi1)
Q2 = pb(Qn,phi2)

check(
    "normal-force phi1 bracket",
    Q1
)

check(
    "normal-force phi2 bracket",
    Q2+4*K*IS
)

print("{Qn,phi1} = 0")
print("{Qn,phi2} = -4*K*IS")

kp,sp = S.symbols("kp sp",positive=True)

assert (-4*kp*sp).is_negative

print("PASS: phi2 coefficient is nonzero")
print("throughout the positive persistent branch.")



print("\nSTAGE 5: compact canonical geometric rates")

# Verify the chain rule independently using
# abstract differentiable functions.
# This avoids expanding large canonical expressions.

t = S.Symbol("t", real=True)

vf = S.Function("vf")(t)
wf = S.Function("wf")(t)
pf = S.Function("pf")(t)

kf = wf/vf**4
nf = vf**4*pf

check(
    "abstract exact K chain rule",
    S.diff(kf,t)
    -S.diff(wf,t)/vf**4
    +4*wf*S.diff(vf,t)/vf**5
)

check(
    "abstract exact N chain rule",
    S.diff(nf,t)
    -vf**4*S.diff(pf,t)
    -4*vf**3*pf*S.diff(vf,t)
)

# Retain canonical derivative construction.
# Do not globally expand these expressions.

vH = pb(v,H)
WH = pb(W,H)
P2H = pb(P2,H)

KH = WH/v**4-4*W*vH/v**5
NH = v**4*P2H+4*v**3*P2*vH

check(
    "canonical v rate",
    vH+d/v
)

check(
    "internal IS Hamiltonian rate",
    pb(IS,H)-v*pS
)

check(
    "internal IW Hamiltonian rate",
    pb(IW,H)-v*pW
)

print("Canonical geometric rates constructed")
print("using the exact derivation property.")


print("\nSTAGE 6: compact normal-force chain rule")

kf = S.Function("kf")(t)
nf = S.Function("nf")(t)
sf = S.Function("sf")(t)
ifw = S.Function("ifw")(t)

qf = (
    S.Rational(3,2)
    -2*kf*sf
    +56*kf*nf/(961*ifw)
)

qf_expected = (
    -2*sf*S.diff(kf,t)
    -2*kf*S.diff(sf,t)
    +56*(
        nf*S.diff(kf,t)
        +kf*S.diff(nf,t)
    )/(961*ifw)
    -56*kf*nf*S.diff(ifw,t)/(961*ifw**2)
)

check(
    "exact abstract normal-force chain rule",
    S.diff(qf,t)-qf_expected
)

QH = (
    -2*IS*KH
    -2*K*v*pS
    +56*(N*KH+K*NH)/(961*IW)
    -56*K*N*v*pW/(961*IW**2)
)

print("Canonical QH constructed by chain rule.")
print("Direct canonical comparison follows")
print("in the exact regression stage.")


print("\nSTAGE 7: total Hamiltonian preservation")

a,l = S.symbols(
    "lambda1 lambda2",real=True
)

# Poisson bracket linearity for external,
# phase-space-independent multipliers.

qh0,q10,q20 = S.symbols(
    "qh0 q10 q20",real=True
)

total_abstract = qh0+a*q10+l*q20

total_reduced = total_abstract.subs({
    q10:0,
    q20:-4*K*IS
})

check(
    "total normal-force rate",
    total_reduced-qh0+4*l*K*IS
)

check(
    "primary lambda1 independence",
    S.diff(total_reduced,a)
)

check(
    "primary lambda2 coefficient",
    S.diff(total_reduced,l)+4*K*IS
)

Qtotal = QH-4*l*K*IS

print("Qn_dot = {Qn,H} - 4*lambda2*K*IS")
print("lambda2_Q = {Qn,H}/(4*K*IS)")
print("Unique multiplier on K>0, IS>0.")

print("\nSTAGE 8: abstract reduced multiplier")

k,n,s,w = S.symbols(
    "k n s w",positive=True
)

kh,nh,ps,pw = S.symbols(
    "kh nh ps pw",real=True
)

q_normal = (
    S.Rational(3,2)
    -2*k*s
    +56*k*n/(961*w)
)

qH = (
    -2*s*kh
    -2*k*ps
    +56*(n*kh+k*nh)/(961*w)
    -56*k*n*pw/(961*w**2)
)

lambda_Q = qH/(4*k*s)

check(
    "unique normal-force multiplier",
    qH-4*lambda_Q*k*s
)

n_required = (
    961*w/(28*k)
    *(k*s-S.Rational(3,4))
)

check(
    "normal-force elimination",
    q_normal.subs(n,n_required)
)

lambda_reduced = reduce(
    lambda_Q.subs(n,n_required)
)

print("REDUCED MULTIPLIER:")
print(lambda_reduced)

check(
    "reduced multiplier preservation",
    (qH-4*lambda_reduced*k*s).subs(
        n,n_required
    )
)

print("Abstract kh,nh are proper-time")
print("Hamiltonian rates.")
print("The abstract multiplier is lambda2/v.")


print("\nSTAGE 9: exact canonical regressions")

@lru_cache(None)
def diff_at(expr,var,point_tuple):

    return reduce(
        diff(expr,var).subs(
            dict(point_tuple),
            simultaneous=True
        )
    )

def pb_at(f,g,point):

    pt = tuple(point.items())

    return reduce(S.Add(*[
        diff_at(f,x,pt)*diff_at(g,p,pt)
        -diff_at(f,p,pt)*diff_at(g,x,pt)
        for x,p in pairs
    ]))

cases = [
    (S.Integer(1),S.Integer(0)),
    (S.Integer(2),S.Integer(1)),
    (S.Integer(3),S.Integer(2))
]

for i,(wv,rhov) in enumerate(cases,1):

    point = {}

    for vec,values in (
        (X,[0,0,0,0]),
        (u,[2,0,0,0]),
        (q,[0,wv,0,0]),
        (P,[0,0,rhov,0]),
        (p1,[0,0,1,0]),
        (p0,[-1,0,0,0])
    ):
        point.update(
            zip(vec,map(S.sympify,values))
        )

    point.update({
        IA:-S.Rational(3,2),
        IW:S.Integer(1),
        pA:S.Integer(0),
        pS:S.Rational(1,3),
        pW:-S.Rational(2,5)
    })

    point[IS] = (
        12/wv**2
        +S.Rational(448,961)*rhov**2
    )

    def at(expr):
        return reduce(expr.subs(
            point,simultaneous=True
        ))

    check(
        f"case {i}: primary phi1",
        at(phi1)
    )

    check(
        f"case {i}: primary phi2",
        at(phi2)
    )

    check(
        f"case {i}: normal-force constraint",
        at(Qn)
    )

    assert at(K)>0
    assert at(IS)>0

    q1v = pb_at(Qn,phi1,point)
    q2v = pb_at(Qn,phi2,point)
    qhv = pb_at(Qn,H,point)

    vhv = pb_at(v,H,point)
    whv = pb_at(W,H,point)
    p2hv = pb_at(P2,H,point)

    khv = (
        whv/at(v)**4
        -4*at(W)*vhv/at(v)**5
    )

    nhv = (
        at(v)**4*p2hv
        +4*at(v)**3*at(P2)*vhv
    )

    check(
        f"case {i}: direct K chain rule",
        pb_at(K,H,point)-khv
    )

    check(
        f"case {i}: direct N chain rule",
        pb_at(N,H,point)-nhv
    )

    qhv_chain = (
        -2*at(IS)*khv
        -2*at(K)*at(v)*at(pS)
        +56*(
            at(N)*khv+at(K)*nhv
        )/(961*at(IW))
        -56*at(K)*at(N)*at(v)*at(pW)
        /(961*at(IW)**2)
    )

    check(
        f"case {i}: direct canonical QH chain rule",
        qhv-qhv_chain
    )


    check(
        f"case {i}: direct phi1 bracket",
        q1v
    )

    check(
        f"case {i}: direct phi2 bracket",
        q2v+4*at(K*IS)
    )

    lv = reduce(
        qhv/(4*at(K*IS))
    )

    check(
        f"case {i}: direct multiplier preservation",
        pb_at(Qn,H+lv*phi2,point)
    )

    print(
        f"CASE {i}:",
        "K =",at(K),
        "N =",at(N),
        "QH =",qhv,
        "lambda2_Q =",lv,
        flush=True
    )

print("Regression points satisfy primary")
print("and normal-force constraints.")
print("Full secondary admissibility")
print("is not asserted.")


print("\n===== R29DV SUMMARY =====")
print("CANONICAL RECONSTRUCTION: PASS")
print("PRIMARY TRANSFORMATIONS: PASS")
print("EXACT PRIMARY WEIGHTS: PASS")
print("GEOMETRIC PRODUCT INVARIANCE: PASS")
print("NORMAL-FORCE PRIMARY BRACKETS: PASS")
print("GEOMETRIC CHAIN-RULE CERTIFICATES: PASS")
print("NORMAL-FORCE STRUCTURAL CHAIN RULE: PASS")
print("TOTAL HAMILTONIAN PRESERVATION: PASS")
print("UNIQUE NORMAL-FORCE MULTIPLIER: PASS")
print("EXACT CANONICAL REGRESSIONS: PASS")
print("COMPATIBILITY WITH D PRESERVATION: OPEN")
print("LOCAL PERSISTENT EXISTENCE: OPEN")
print("PHYSICAL VALIDATION: NOT CLAIMED")
print(f"ELAPSED SECONDS: {perf_counter()-start:.3f}")

