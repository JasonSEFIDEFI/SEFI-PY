"""
CP098 R29DU

Exact geometric-internal forcing elimination.

Combine the necessary fixed-IA normal-force
condition with the reduced internal equations.

Domain:
v > 0, W > 0, IW > 0, IS > 0,
P2 >= 0 on the primary constraint surface.

No persistent existence assumed.
"""

import sympy as S
import runpy
import contextlib
import io

from pathlib import Path
from time import perf_counter

start = perf_counter()

print("===== CP098 R29DU =====")
print("GEOMETRIC-INTERNAL FORCING ELIMINATION")
print("SymPy:", S.__version__)

folder = Path(__file__).parent

with contextlib.redirect_stdout(io.StringIO()):
    ns = runpy.run_path(
        str(folder/"CP098_T90C_R27U.py")
    )

H,v,W,C = (
    ns[k] for k in ("H","v","W","C")
)

IA,IS,IW,pA,pS,pW = (
    ns[k] for k in
    ("IA","IS","IW","pA","pS","pW")
)

P = ns["P"]

eta = S.diag(-1,1,1,1)
P2 = (P.T*eta*P)[0]

fixed_A = {
    IA:-S.Rational(3,2),
    pA:S.Integer(0)
}

def check(label,residual):

    result = S.factor(S.cancel(residual))

    if result != 0:
        result = S.simplify(result)

    assert result == 0, (label,result)

    print("PASS:",label,flush=True)


print("\nSTAGE 1: canonical normal-force reconstruction")

Q = (-S.diff(H,IA)).subs(fixed_A)

Q_expected = (
    3*v/2
    -2*IS*W/v**3
    +56*v*W*P2/(961*IW)
)

check(
    "canonical fixed IA normal force",
    Q-Q_expected
)

F = 2*W*P2/(31*IW**2)

pW_rate = (-S.diff(H,IW)).subs(fixed_A)/v

check(
    "canonical internal forcing",
    pW_rate+IW+F
)


print("\nSTAGE 2: invariant geometric variables")

K = W/v**4
N = v**4*P2

check(
    "geometric product identity",
    K*N-W*P2
)

check(
    "normal force in invariant variables",
    Q/v
    -S.Rational(3,2)
    +2*K*IS
    -56*K*N/(961*IW)
)

check(
    "forcing in invariant variables",
    F-2*K*N/(31*IW**2)
)

# Finite positive reparameterization scaling.
# v -> alpha*v
# W -> alpha**4*W
# P -> P/alpha**2

alpha = S.Symbol("alpha",positive=True)

vv,ww = S.symbols("vv ww",positive=True)
nn = S.Symbol("nn",nonnegative=True)

check(
    "K reparameterization invariance",
    alpha**4*ww/(alpha*vv)**4
    -ww/vv**4
)

check(
    "N reparameterization invariance",
    (alpha*vv)**4*nn/alpha**4
    -vv**4*nn
)

print("K = W/v**4")
print("N = v**4*P2")
print("K > 0")
print("N >= 0")


print("\nSTAGE 3: abstract exact elimination")

k,s,w = S.symbols("k s w",positive=True)
n = S.Symbol("n",nonnegative=True)

q_normal = (
    S.Rational(3,2)
    -2*k*s
    +56*k*n/(961*w)
)

forcing = 2*k*n/(31*w**2)

n_required = (
    961*w/(28*k)
    *(k*s-S.Rational(3,4))
)

check(
    "normal-force momentum elimination",
    q_normal.subs(n,n_required)
)

forcing_required = (
    31/(14*w)
    *(k*s-S.Rational(3,4))
)

check(
    "eliminated internal forcing",
    forcing.subs(n,n_required)
    -forcing_required
)

check(
    "normal-force residual identity",
    forcing-forcing_required
    -31*q_normal/(28*w)
)

print("ON Q=0:")
print("N = 961*IW/(28*K)*(K*IS-3/4)")
print("F = 31/(14*IW)*(K*IS-3/4)")


print("\nSTAGE 4: geometric positivity bound")

check(
    "positive excess identity",
    k*s-S.Rational(3,4)
    +q_normal/2
    -28*k*n/(961*w)
)

excess = 28*k*n/(961*w)

assert excess.is_nonnegative is True

n_positive = S.Symbol("n_positive",positive=True)

assert excess.subs(n,n_positive).is_positive

check(
    "zero momentum threshold",
    n_required.subs(k,3/(4*s))
)

check(
    "zero forcing threshold",
    forcing_required.subs(k,3/(4*s))
)

print("NECESSARY GEOMETRIC BOUND:")
print("K*IS >= 3/4")
print("K >= 3/(4*IS)")
print("Equality iff P2=0")
print("Strict inequality iff P2>0")


print("\nSTAGE 5: curvature reconstruction")

acc = S.Symbol("acc",real=True)

# acc denotes the proper-time second
# derivative of IW.

reduced_equation = (
    acc+w+forcing_required
)

k_required = (
    S.Rational(3,4)/s
    -14*w*(acc+w)/(31*s)
)

check(
    "geometric reconstruction",
    reduced_equation.subs(k,k_required)
)

check(
    "geometric reconstruction factorization",
    reduced_equation
    -31*s/(14*w)*(k-k_required)
)

print("K = 3/(4*IS)")
print("    -14*IW*(IW''+IW)/(31*IS)")


print("\nSTAGE 6: momentum reconstruction")

n_from_acc = (
    -31*w**2*(acc+w)/(2*k)
)

check(
    "momentum from internal acceleration",
    forcing.subs(n,n_from_acc)+acc+w
)

check(
    "combined reconstruction consistency",
    (n_required-n_from_acc).subs(k,k_required)
)

print("N = -31*IW**2*(IW''+IW)/(2*K)")
print("P2 = N/v**4")

print("These are necessary reconstruction")
print("relations, not sufficient conditions")
print("for a canonical trajectory.")


print("\nSTAGE 7: internal Wronskian reduction")

ps,pw = S.symbols("ps pw",real=True)

J = s*pw-w*ps

coords = (s,w,ps,pw)

rates = (
    ps,
    pw,
    -s,
    -w-forcing_required
)

def derivative(expr):

    return sum(
        S.diff(expr,x)*rate
        for x,rate in zip(coords,rates)
    )

J_rate = derivative(J)

check(
    "eliminated Wronskian derivative",
    J_rate+s*forcing_required
)

check(
    "Wronskian geometric relation",
    J_rate
    +31*s/(14*w)
    *(k*s-S.Rational(3,4))
)

print("J' = -31*IS/(14*IW)*(K*IS-3/4)")


print("\nSTAGE 8: oscillator energy bound")

amplitude = S.Symbol(
    "amplitude",positive=True
)

fraction = S.Symbol(
    "fraction",positive=True
)

# Write IS = amplitude*fraction,
# with 0 < fraction <= 1.
#
# The oscillator invariant implies
# amplitude = sqrt(IS**2+pS**2).

check(
    "amplitude-bound algebra",
    (3/(4*s)-3/(4*amplitude)).subs(
        s,amplitude*fraction
    )
    -3*(1-fraction)/(4*amplitude*fraction)
)

delta = S.Symbol("delta",nonnegative=True)

gap = (
    3*delta/(4*amplitude)
)

assert gap.is_nonnegative

check(
    "amplitude-bound positivity parameterization",
    (
        3*(1-fraction)/(4*amplitude*fraction)
    ).subs(fraction,1/(1+delta))
    -gap
)

print("From R29DS:")
print("amplitude = sqrt(IS**2+pS**2)")
print("amplitude is constant")
print("0 < IS <= amplitude")
print("Therefore:")
print("K >= 3/(4*IS) >= 3/(4*amplitude)")


print("\nSTAGE 9: conditional endpoint obstruction")

# If IS approaches zero from above while
# the normal-force relation persists,
# the lower bound on K diverges.

epsilon = S.Symbol("epsilon",positive=True)

bound = 3/(4*epsilon)

assert S.limit(
    bound,epsilon,0,dir="+"
) == S.oo

print("PASS: K lower bound diverges as IS -> 0+")
print("If a persistent branch approaches")
print("an IS zero, K cannot remain bounded.")
print("This does not establish that a")
print("canonical trajectory reaches that zero.")


print("\nSTAGE 10: exact algebraic regressions")

cases = [
    (
        S.Rational(3,4),
        S.Integer(1),
        S.Integer(1)
    ),
    (
        S.Integer(1),
        S.Integer(1),
        S.Integer(1)
    ),
    (
        S.Integer(2),
        S.Rational(3,2),
        S.Rational(5,4)
    ),
    (
        S.Rational(5,2),
        S.Integer(3),
        S.Rational(2,3)
    )
]

for i,(kv,sv,wv) in enumerate(cases,1):

    point = {
        k:kv,
        s:sv,
        w:wv
    }

    nv = S.factor(n_required.subs(point))
    fv = S.factor(forcing_required.subs(point))

    assert nv >= 0
    assert fv >= 0

    point[n] = nv

    check(
        f"case {i}: normal force",
        q_normal.subs(point)
    )

    check(
        f"case {i}: forcing agreement",
        forcing.subs(point)-fv
    )

    av = -wv-fv

    point[acc] = av

    check(
        f"case {i}: geometric reconstruction",
        k_required.subs(point)-kv
    )

    check(
        f"case {i}: momentum reconstruction",
        n_from_acc.subs(point)-nv
    )

    assert (nv == 0) == (fv == 0)

    print(
        f"CASE {i}:",
        "K =",kv,
        "N =",nv,
        "F =",fv,
        "IW'' =",av
    )


print("\n===== R29DU SUMMARY =====")
print("CANONICAL NORMAL FORCE: PASS")
print("CANONICAL INTERNAL FORCING: PASS")
print("GEOMETRIC INVARIANCE: PASS")
print("EXACT FORCING ELIMINATION: PASS")
print("GEOMETRIC POSITIVITY BOUND: PASS")
print("CURVATURE RECONSTRUCTION: PASS")
print("MOMENTUM RECONSTRUCTION: PASS")
print("WRONSKIAN REDUCTION: PASS")
print("OSCILLATOR AMPLITUDE BOUND: PASS")
print("CONDITIONAL ENDPOINT OBSTRUCTION: PASS")
print("EXACT ALGEBRAIC REGRESSIONS: PASS")
print("LOCAL PERSISTENT EXISTENCE: OPEN")
print("FULL GEOMETRIC PRESERVATION: OPEN")
print("PHYSICAL VALIDATION: NOT CLAIMED")
print(f"ELAPSED SECONDS: {perf_counter()-start:.3f}")

