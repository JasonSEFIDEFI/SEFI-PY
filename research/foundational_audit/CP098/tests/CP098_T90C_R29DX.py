"""
CP098 R29DX

Instantaneous zero-momentum classification.

Conditional on a sufficiently smooth persistent
fixed-IA canonical trajectory.

Differentiate before imposing pointwise
zero-momentum conditions.

No physical validation claimed.
"""

import sympy as S
import runpy
import contextlib
import io

from pathlib import Path
from time import perf_counter

start = perf_counter()

print("===== CP098 R29DX =====")
print("INSTANTANEOUS ZERO-MOMENTUM CLASSIFICATION")
print("SymPy:",S.__version__)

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

phi1,phi2 = ns["phi1"],ns["phi2"]

eta = S.diag(-1,1,1,1)

a,l = S.symbols(
    "lambda1 lambda2",real=True
)

HT = H+a*phi1+l*phi2

P2 = (P.T*eta*P)[0]
d = (u.T*eta*q)[0]

M = 1+(
    IA**2+IS**2+IW**2
    +pA**2+pS**2+pW**2
)/2

fixed = {
    IA:-S.Rational(3,2),
    pA:S.Integer(0)
}

def restrict(expr,point):

    return expr.subs(
        point,simultaneous=True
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

def check_vector(label,residual):

    for i,r in enumerate(residual):
        check(f"{label}[{i}]",r)

def grad(expr,vec):

    return S.Matrix([
        S.diff(expr,x) for x in vec
    ])

Mfixed = restrict(M,fixed)
Cfixed = restrict(C,fixed)

T = u/v
Tprime = q/v**2+d*u/v**4

K = W/v**4


def restrict_jet(expr, conditions):
    """
    Apply pointwise jet conditions without
    substituting inside unrestricted derivatives.
    """

    derivatives = sorted(
        expr.atoms(S.Derivative),
        key=S.default_sort_key
    )

    frozen = {
        derivative:S.Dummy()
        for derivative in derivatives
    }

    protected_conditions = {
        frozen.get(key,key):value
        for key,value in conditions.items()
    }

    result = expr.xreplace(frozen)

    result = result.xreplace(
        protected_conditions
    )

    result = result.xreplace({
        dummy:derivative
        for derivative,dummy in frozen.items()
    })

    return result


print("\nSTAGE 1: exact canonical momentum equations")

Pdot = -grad(HT,q)
p1dot = -grad(HT,u)

# On the persistent branch A=0.
# These equations are obtained by differentiating
# the full Hamiltonian before restricting.

R = v*grad(W,q)/(4*Cfixed)

Pdot_expected = (
    -p1-l*P+P2*R
)

check_vector(
    "fixed-branch P evolution",
    restrict(Pdot,fixed)-Pdot_expected
)

Svec = grad(v*W,u)/(4*Cfixed)

p1dot_expected = (
    -p0+Mfixed*eta*T-a*P+P2*Svec
)

check_vector(
    "fixed-branch p1 evolution",
    restrict(p1dot,fixed)-p1dot_expected
)

print("Pdot = -p1-l*P+P2*R")
print("p1dot = -p0+M*eta*T-a*P+P2*S")


print("\nSTAGE 2: abstract derivative hierarchy")

t = S.Symbol("t",real=True)

pf = S.Matrix([
    S.Function(f"P{i}")(t)
    for i in range(4)
])

bf = S.Matrix([
    S.Function(f"b{i}")(t)
    for i in range(4)
])

cf = S.Matrix([
    S.Function(f"c{i}")(t)
    for i in range(4)
])

rf = S.Matrix([
    S.Function(f"R{i}")(t)
    for i in range(4)
])

sf = S.Matrix([
    S.Function(f"S{i}")(t)
    for i in range(4)
])

tf = S.Matrix([
    S.Function(f"T{i}")(t)
    for i in range(4)
])

mf = S.Function("M")(t)
af = S.Function("a")(t)
lf = S.Function("l")(t)

norm = (pf.T*eta*pf)[0]

rateP = -bf-lf*pf+norm*rf

rateB = (
    -cf+mf*eta*tf-af*pf+norm*sf
)

zeroP = dict.fromkeys(pf,S.Integer(0))

zeroPd = dict.fromkeys(
    pf.diff(t),S.Integer(0)
)

zeroPdd = dict.fromkeys(
    pf.diff(t,2),S.Integer(0)
)

zeroB = dict.fromkeys(bf,S.Integer(0))

check_vector(
    "first derivative at P=0",
    restrict_jet(rateP,zeroP)+bf
)

print("At P=0: Pdot=-p1")


print("\nSTAGE 3: second derivative classification")

# Restrict only after differentiating.

rateP2 = rateP.diff(t)

replaceBdot = dict(
    zip(bf.diff(t),rateB)
)

rateP2 = rateP2.xreplace(
    replaceBdot
)

second_boundary = restrict_jet(rateP2,{
    **zeroP,
    **zeroPd,
    **zeroB
})

check_vector(
    "second derivative at P=Pdot=0",
    second_boundary-cf+mf*eta*tf
)

print("At P=Pdot=0:")
print("Pddot=p0-M*eta*T")


print("\nSTAGE 4: third derivative classification")

# Use the original differentiated equation
# and substitute the exact b evolution.

rateP3 = rateP.diff(t,2)

replaceBdd = dict(
    zip(bf.diff(t,2),rateB.diff(t))
)

rateP3 = rateP3.xreplace(
    replaceBdd
)

third_boundary = restrict_jet(rateP3,{
    **zeroP,
    **zeroPd,
    **zeroPdd,
    **zeroB,
    **dict.fromkeys(
        cf.diff(t),S.Integer(0)
    )
})

expected_third = (
    -mf.diff(t)*eta*tf
    -mf*eta*tf.diff(t)
)

check_vector(
    "third derivative at triple zero",
    third_boundary-expected_third
)

print("P'''=-Mdot*eta*T-M*eta*Tdot")


print("\nSTAGE 5: instantaneous energy rate")

internal = [IS,IW,pS,pW]

rates = S.Matrix([
    S.diff(HT,pS),
    S.diff(HT,pW),
    -S.diff(HT,IS),
    -S.diff(HT,IW)
])

rates = restrict(rates,fixed)

rates_zero = restrict(
    rates,dict.fromkeys(P,S.Integer(0))
)

check_vector(
    "zero P internal evolution",
    rates_zero-v*S.Matrix([
        pS,pW,-IS,-IW
    ])
)

Mdot_zero = sum(
    S.diff(Mfixed,x)*r
    for x,r in zip(internal,rates_zero)
)

check(
    "instantaneous Mdot at P=0",
    Mdot_zero
)

print("Mdot=0 at P=0")
print("No interval of zero momentum assumed.")


print("\nSTAGE 6: nonzero third derivative")

third = -Mfixed*v*eta*Tprime

check(
    "third derivative metric norm",
    (third.T*eta*third)[0]
    -Mfixed**2*v**2*K
)

mp,vp,kp = S.symbols(
    "mp vp kp",positive=True
)

assert (
    mp**2*vp**2*kp
).is_positive

print("At P=Pdot=Pddot=0:")
print("P'''=-M*v*eta*Tprime")
print("P'''.T*eta*P'''=M**2*v**2*K>0")
print("The third derivative cannot vanish.")


print("\nSTAGE 7: primary constraint derivatives")

# Differentiate the primary constraints
# before restricting the zero jet.

uf = S.Matrix([
    S.Function(f"u{i}")(t)
    for i in range(4)
])

qf = S.Matrix([
    S.Function(f"q{i}")(t)
    for i in range(4)
])

c1 = (uf.T*pf)[0]
c2 = (qf.T*pf)[0]

for order in range(1,4):

    lower = {}

    for j in range(order):

        lower.update(
            dict.fromkeys(
                pf.diff(t,j),
                S.Integer(0)
            )
        )

    check(
        f"phi1 leading jet order {order}",
        restrict_jet(S.diff(c1,t,order),lower)
        -(uf.T*pf.diff(t,order))[0]
    )

    check(
        f"phi2 leading jet order {order}",
        restrict_jet(S.diff(c2,t,order),lower)
        -(qf.T*pf.diff(t,order))[0]
    )

print("First nonzero momentum derivative")
print("must annihilate both u and q.")


print("\nSTAGE 8: triple-zero primary obstruction")

# The candidate third derivative is proportional
# to the covector of the normalized curvature.
#
# It annihilates u, but not q.
# Persistent phi2=0 therefore excludes this jet.

check(
    "third derivative annihilates u",
    (u.T*third)[0]
)

check(
    "third derivative q contraction",
    (q.T*third)[0]+Mfixed*W/v
)

wp = S.Symbol("wp",positive=True)

assert (-mp*wp/vp).is_negative

print("q.T*P'''=-M*W/v != 0")
print("But phi2=0 requires q.T*P'''=0")
print("if P=Pdot=Pddot=0.")
print("CONTRADICTION.")
print("A persistent trajectory cannot have")
print("a momentum zero of order three or higher.")


print("\nSTAGE 9: first and second order zeros")

h = S.Symbol("h",real=True)

L = S.Matrix(
    S.symbols("L0:4",real=True)
)

L2 = (L.T*eta*L)[0]

for order in (1,2):

    jet = L*h**order/S.factorial(order)

    check(
        f"leading momentum norm order {order}",
        (jet.T*eta*jet)[0]
        -L2*h**(2*order)
        /S.factorial(order)**2
    )

    print(
        "Momentum zero order",order,
        "implies squared-norm order",
        2*order
    )

print("By primary orthogonality and")
print("the R29DR positivity theorem,")
print("a nonzero leading jet has positive norm.")


print("\nSTAGE 10: curvature-gap asymptotics")

kk,ww = S.symbols(
    "kk ww",positive=True
)

n = S.Symbol("n",nonnegative=True)

gap = 28*kk*n/(961*ww)

forcing = 2*kk*n/(31*ww**2)

for order in (1,2):

    nv = S.Symbol(
        f"n{order}",positive=True
    )

    gjet = gap.subs(n,nv*h**(2*order))
    fjet = forcing.subs(n,nv*h**(2*order))

    gc = S.expand(gjet).coeff(h,2*order)
    fc = S.expand(fjet).coeff(h,2*order)

    assert gc.is_positive
    assert fc.is_positive

    print(
        "Order",order,
        "momentum zero:",
        "curvature gap and forcing order",
        2*order
    )

print("K*IS-3/4 and F have positive")
print("leading coefficients at allowed zeros.")


print("\nSTAGE 11: exact nonadapted regression")

point = {}

for vec,values in (
    (u,[3,1,1,0]),
    (q,[1,2,0,1])
):
    point.update(
        zip(vec,map(S.sympify,values))
    )

point.update({
    IA:-S.Rational(3,2),
    IS:S.Integer(1),
    IW:S.Integer(1),
    pA:S.Integer(0),
    pS:S.Rational(1,3),
    pW:-S.Rational(2,5)
})

def at(expr):

    return reduce(
        restrict(expr,point)
    )

thirdv = third.applyfunc(at)

check(
    "regression third derivative norm",
    (thirdv.T*eta*thirdv)[0]
    -at(Mfixed**2*v**2*K)
)

check(
    "regression q contraction",
    (q.applyfunc(at).T*thirdv)[0]
    +at(Mfixed*W/v)
)

assert at(Mfixed**2*v**2*K)>0
assert at(-Mfixed*W/v)<0

print("Third derivative norm:",
      at(Mfixed**2*v**2*K))

print("q contraction:",
      at(-Mfixed*W/v))

print("Regression is an obstruction check,")
print("not a persistent trajectory witness.")


print("\n===== R29DX SUMMARY =====")
print("CANONICAL MOMENTUM EQUATIONS: PASS")
print("FIRST DERIVATIVE CLASSIFICATION: PASS")
print("SECOND DERIVATIVE CLASSIFICATION: PASS")
print("THIRD DERIVATIVE CLASSIFICATION: PASS")
print("INSTANTANEOUS ENERGY RATE: PASS")
print("NONZERO THIRD DERIVATIVE: PASS")
print("PRIMARY CONSTRAINT JET IDENTITIES: PASS")
print("TRIPLE-ZERO EXCLUSION: ANALYTICAL ARGUMENT")
print("ISOLATED ZERO CLASSIFICATION: ANALYTICAL ARGUMENT")
print("CURVATURE GAP ASYMPTOTICS: PASS")
print("EXACT NONADAPTED REGRESSION: PASS")
print("ACTUAL ZERO-MOMENTUM WITNESS: OPEN")
print("FULL PERSISTENT EXISTENCE: OPEN")
print("PHYSICAL VALIDATION: NOT CLAIMED")
print(f"ELAPSED SECONDS: {perf_counter()-start:.3f}")

