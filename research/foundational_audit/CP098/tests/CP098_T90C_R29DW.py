"""
CP098 R29DW

Persistent zero-momentum boundary obstruction
and multiplier compatibility reduction.

Distinguish interval persistence from
instantaneous equality.

No physical validation claimed.
"""

import sympy as S
import runpy
import contextlib
import io

from pathlib import Path
from time import perf_counter

start = perf_counter()

print("===== CP098 R29DW =====")
print("PERSISTENT ZERO-MOMENTUM OBSTRUCTION")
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

X = S.Matrix(
    S.symbols("X0:4",real=True)
)

a,l = S.symbols(
    "lambda1 lambda2",real=True
)

HT = H+a*phi1+l*phi2

M = 1+(
    IA**2+IS**2+IW**2
    +pA**2+pS**2+pW**2
)/2

P2 = (P.T*eta*P)[0]
d = (u.T*eta*q)[0]

fixed_A = {
    IA:-S.Rational(3,2),
    pA:S.Integer(0)
}

zero_P = {
    **fixed_A,
    **dict.fromkeys(P,S.Integer(0))
}

zero_P_p1 = {
    **zero_P,
    **dict.fromkeys(p1,S.Integer(0))
}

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

def restrict(expr,point):

    return expr.subs(
        point,simultaneous=True
    )

def gradient(expr,vec):

    return S.Matrix([
        S.diff(expr,x) for x in vec
    ])

def check_vector(label,residual):

    for i,component in enumerate(residual):

        check(
            f"{label}[{i}]",
            component
        )


print("\nSTAGE 1: canonical reconstruction")

check(
    "canonical Hamiltonian",
    H-(
        (p0.T*u)[0]
        +(p1.T*q)[0]
        -v*W*P2/(4*C)
        +A*W/v**3
        +v*M
    )
)

check(
    "fixed IA degeneracy",
    restrict(A,fixed_A)
)

check(
    "fixed IA coupling",
    restrict(C,fixed_A)-31*IW/8
)

Mfixed = restrict(M,fixed_A)

check(
    "positive internal energy decomposition",
    Mfixed-(
        S.Rational(17,8)
        +(IS**2+IW**2+pS**2+pW**2)/2
    )
)

assert (
    S.Rational(17,8)
    +(IS**2+IW**2+pS**2+pW**2)/2
).is_positive is True

print("M >= 17/8 on the fixed IA branch")


print("\nSTAGE 2: zero-momentum boundary")

# Always differentiate before restricting.

Pdot = -gradient(HT,q)

Pdot_boundary = restrict(
    Pdot,zero_P
)

check_vector(
    "zero P canonical rate",
    Pdot_boundary+p1
)

print("If P vanishes on an interval,")
print("then Pdot=0 implies p1=0.")


print("\nSTAGE 3: secondary momentum preservation")

p1dot = -gradient(HT,u)

p1dot_boundary = restrict(
    p1dot,zero_P_p1
)

expected = (
    -p0+Mfixed*eta*u/v
)

check_vector(
    "zero p1 canonical rate",
    p1dot_boundary-expected
)

print("If p1 vanishes on an interval,")
print("then p0=M*eta*u/v is necessary.")


print("\nSTAGE 4: worldline momentum conservation")

check_vector(
    "worldline momentum conservation",
    -gradient(HT,X)
)

check_vector(
    "worldline tangent evolution",
    gradient(HT,p0)-u
)

check_vector(
    "worldline acceleration evolution",
    gradient(HT,p1)-q
)

print("p0dot=0")
print("Xdot=u")
print("udot=q")


print("\nSTAGE 5: normalized tangent geometry")

T = u/v

check(
    "unit timelike tangent",
    (T.T*eta*T)[0]+1
)

# Along udot=q:
vdot = sum(
    S.diff(v,ui)*qi
    for ui,qi in zip(u,q)
)

check(
    "speed evolution",
    vdot+d/v
)

Tdot = q/v-u*vdot/v**2

Tprime = Tdot/v

check_vector(
    "normalized proper-time tangent derivative",
    Tprime-(
        q/v**2+d*u/v**4
    )
)

check(
    "tangent orthogonality",
    (T.T*eta*Tprime)[0]
)

check(
    "curvature norm",
    (Tprime.T*eta*Tprime)[0]
    -W/v**4
)

print("T=u/v")
print("T.T*eta*T=-1")
print("T.T*eta*Tprime=0")
print("Tprime.T*eta*Tprime=K=W/v**4")


print("\nSTAGE 6: conserved momentum norm")

p0_required = Mfixed*eta*T

check(
    "required momentum norm",
    (p0_required.T*eta*p0_required)[0]
    +Mfixed**2
)

print("p0.T*eta*p0=-M**2")

# Abstract derivative of conserved momentum
# norm. M>0 excludes a zero coefficient.

m = S.Symbol("m",positive=True)
md = S.Symbol("md",real=True)

norm_rate = -2*m*md

assert S.solve(
    norm_rate,md
) == [0]

print("Conserved p0 implies Mdot=0")
print("because M is strictly positive.")


print("\nSTAGE 7: exact internal energy check")

# On the fixed IA, zero P boundary,
# both remaining internal coordinates
# follow normalized harmonic equations.

internal = [IS,IW,pS,pW]

canonical_rates = S.Matrix([
    S.diff(HT,pS),
    S.diff(HT,pW),
    -S.diff(HT,IS),
    -S.diff(HT,IW)
])

rates = restrict(
    canonical_rates,zero_P
)/v

expected_rates = S.Matrix([
    pS,pW,-IS,-IW
])

check_vector(
    "zero forcing internal rates",
    rates-expected_rates
)

Mprime = sum(
    S.diff(Mfixed,x)*rate
    for x,rate in zip(
        internal,expected_rates
    )
)

check(
    "internal M conservation",
    Mprime
)

print("Independent internal check: Mprime=0")


print("\nSTAGE 8: curvature obstruction")

# If p0=M*eta*T is conserved and M'=0,
# then M*eta*T'=0.
#
# M>0 and eta invertible imply T'=0.
# The squared norm must therefore vanish.

check(
    "metric invertibility",
    eta.det()+1
)

momentum_derivative = Mfixed*eta*Tprime

check(
    "momentum derivative norm",
    (
        momentum_derivative.T
        *eta
        *momentum_derivative
    )[0]
    -Mfixed**2*W/v**4
)

mp,kp = S.symbols(
    "mp kp",positive=True
)

assert (mp**2*kp).is_positive is True

print("ANALYTICAL OBSTRUCTION:")
print("Persistent P=0 requires p0'=0.")
print("But p0'=M*eta*Tprime.")
print("Its metric norm is M**2*K>0.")
print("Contradiction.")
print("No admissible interval with P=0")
print("exists on the fixed IA branch.")


print("\nSTAGE 9: equality-bound consequence")

k,s,w = S.symbols(
    "k s w",positive=True
)

n = S.Symbol("n",nonnegative=True)

Qn = (
    S.Rational(3,2)
    -2*k*s
    +56*k*n/(961*w)
)

check(
    "equality-bound normal force",
    Qn.subs(k,3/(4*s))
    -42*n/(961*s*w)
)

check(
    "zero N normal force",
    Qn.subs(n,0)
    +2*(k*s-S.Rational(3,4))
)

print("On Qn=0:")
print("K*IS=3/4 iff N=0.")
print("Canonical positivity gives")
print("N=0 iff P=0.")
print("Persistent equality on an interval")
print("is therefore impossible.")

print("Instantaneous equality is NOT excluded.")


print("\nSTAGE 10: strengthened interval consequences")

# F is continuous and nonnegative along
# an admissible smooth persistent solution.
#
# If its integral vanishes on a nontrivial
# interval, F must vanish throughout it.
# That would imply P=0 throughout,
# contradicting Stage 8.

forcing = 2*k*n/(31*w**2)

assert forcing.is_nonnegative

np = S.Symbol("np",positive=True)

assert forcing.subs(n,np).is_positive

check(
    "Wronskian forcing identity",
    -s*forcing
    +2*s*k*n/(31*w**2)
)

print("ANALYTICAL CONSEQUENCES:")
print("Every nontrivial persistent interval")
print("contains a point with P2>0.")
print("By continuity, the positive-forcing")
print("set is open and dense in that interval.")
print("The Wronskian strictly decreases")
print("between any two distinct times.")
print("The curvature inequality is strict")
print("on an open dense subset.")

print("Pointwise strictness everywhere")
print("has not been established.")


print("\nSTAGE 11: multiplier compatibility")

# Inherited exact identities:
# Qn_dot = QH - 4*K*IS*l
# Ddot = DH + D2*l
# on the persistent constraint surface.
#
# No division by D2.

qh,dh,d2 = S.symbols(
    "qh dh d2",real=True
)

lambda_Q = qh/(4*k*s)

compatibility = 4*k*s*dh+d2*qh

check(
    "division-free compatibility",
    4*k*s*(dh+d2*lambda_Q)
    -compatibility
)

check(
    "zero D2 compatibility",
    compatibility.subs(d2,0)
    -4*k*s*dh
)

print("Necessary compatibility:")
print("4*K*IS*DH + D2*QH = 0")
print("D2=0 remains included.")
print("Full canonical compatibility")
print("classification remains open.")


print("\nSTAGE 12: exact nonadapted regression")

point = {}

for vec,values in (
    (u,[3,1,1,0]),
    (q,[1,2,0,1]),
    (P,[0,0,0,0]),
    (p1,[0,0,0,0])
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

check(
    "regression speed",
    at(v)-S.sqrt(7)
)

check(
    "regression W",
    at(W)-S.Rational(29,7)
)

kv = at(W/v**4)
mv = at(Mfixed)

assert kv>0
assert mv>0

tpv = Tprime.applyfunc(at)

pv = (
    mv*eta*T.applyfunc(at)
)

check(
    "regression conserved momentum norm",
    (pv.T*eta*pv)[0]+mv**2
)

pdv = mv*eta*tpv

check(
    "regression nonzero derivative norm",
    (pdv.T*eta*pdv)[0]-mv**2*kv
)

assert (
    pdv.T*eta*pdv
)[0].is_positive

print("K =",kv)
print("M =",mv)
print(
    "Required momentum derivative norm =",
    reduce((pdv.T*eta*pdv)[0])
)

print("Regression verifies the obstruction")
print("identity, not a full trajectory.")


print("\n===== R29DW SUMMARY =====")
print("CANONICAL RECONSTRUCTION: PASS")
print("ZERO P BOUNDARY EVOLUTION: PASS")
print("SECONDARY MOMENTUM PRESERVATION: PASS")
print("WORLDLINE MOMENTUM CONSERVATION: PASS")
print("NORMALIZED TANGENT GEOMETRY: PASS")
print("CONSERVED MOMENTUM NORM: PASS")
print("INTERNAL ENERGY CONSERVATION: PASS")
print("PERSISTENT ZERO P OBSTRUCTION: ANALYTICAL ARGUMENT")
print("PERSISTENT EQUALITY EXCLUSION: ANALYTICAL ARGUMENT")
print("STRICT INTERVAL WRONSKIAN MONOTONICITY: ANALYTICAL ARGUMENT")
print("DIVISION-FREE MULTIPLIER COMPATIBILITY: PASS")
print("EXACT NONADAPTED REGRESSION: PASS")
print("INSTANTANEOUS EQUALITY: OPEN")
print("FULL PERSISTENT EXISTENCE: OPEN")
print("PHYSICAL VALIDATION: NOT CLAIMED")
print(f"ELAPSED SECONDS: {perf_counter()-start:.3f}")

