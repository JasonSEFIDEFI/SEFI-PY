"""
CP098 R29DZ

Strict internal dynamical consequences
of the R29DY zero-momentum obstruction.

Conditional on admissible sufficiently
smooth persistent canonical trajectories
in the positive sector.

No persistent existence or physical
validation claimed.
"""

import sympy as S
import runpy
import contextlib
import io

from pathlib import Path
from time import perf_counter

start = perf_counter()

print("===== CP098 R29DZ =====")
print("STRICT INTERNAL DYNAMICAL OBSTRUCTIONS")
print("SymPy:",S.__version__)

folder = Path(__file__).parent

with contextlib.redirect_stdout(io.StringIO()):
    ns = runpy.run_path(
        str(folder/"CP098_T90C_R27U.py")
    )

H,A,C,v,W = (
    ns[k] for k in
    ("H","A","C","v","W")
)

P = ns["P"]

IA,IS,IW,pA,pS,pW = (
    ns[k] for k in
    ("IA","IS","IW","pA","pS","pW")
)

eta = S.diag(-1,1,1,1)

P2 = (P.T*eta*P)[0]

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


print("\nSTAGE 1: canonical reconstruction")

check(
    "fixed IA coupling",
    restrict(C,fixed)-31*IW/8
)

check(
    "fixed IA degeneracy",
    restrict(A,fixed)
)

Fcanonical = 2*W*P2/(31*IW**2)

canonical_rates = [
    S.diff(H,pS),
    S.diff(H,pW),
    -S.diff(H,IS),
    -S.diff(H,IW)
]

expected_rates = [
    pS,pW,-IS,-IW-Fcanonical
]

for i,(rate,expected) in enumerate(
    zip(canonical_rates,expected_rates)
):

    check(
        f"proper-time internal equation {i}",
        restrict(rate,fixed)/v-expected
    )

print("ISprime=pS")
print("pSprime=-IS")
print("IWprime=pW")
print("pWprime=-IW-F")


print("\nSTAGE 2: positive-sector reduction")

s,w,k,n = S.symbols(
    "s w k n",positive=True
)

ps,pw = S.symbols(
    "ps pw",real=True
)

f = S.Symbol("f",positive=True)

K = W/v**4
N = v**4*P2

check(
    "geometric forcing reconstruction",
    Fcanonical-2*K*N/(31*IW**2)
)

forcing = 2*k*n/(31*w**2)

assert forcing.is_positive

Qn = (
    S.Rational(3,2)
    -2*k*s
    +56*k*n/(961*w)
)

gap = 28*k*n/(961*w)

check(
    "normal-force curvature gap",
    Qn+2*(k*s-S.Rational(3,4)-gap)
)

assert gap.is_positive

print("Inherited R29DY result: N>0.")
print("Consequently F>0 and K*IS>3/4.")
print("Persistent existence is not assumed proven.")


print("\nSTAGE 3: exact internal derivation")

variables = [s,w,ps,pw]

rates = [
    ps,pw,-s,-w-f
]

def D(expr):

    return sum(
        S.diff(expr,x)*rate
        for x,rate in zip(variables,rates)
    )

J = s*pw-w*ps

R = w/s

check(
    "Wronskian evolution",
    D(J)+s*f
)

check(
    "relative amplitude derivative",
    D(R)-J/s**2
)

check(
    "weighted amplitude derivative",
    D(s**2*D(R))+s*f
)

check(
    "relative amplitude second derivative",
    D(D(R))
    +f/s
    +2*ps*J/s**3
)

print("Jprime=-IS*F<0")
print("Rprime=J/IS**2")
print("(IS**2*Rprime)'=-IS*F<0")


print("\nSTAGE 4: stationary point classification")

# At a stationary point R'=0,
# J=0 and pw=w*ps/s.

stationary = {
    pw:w*ps/s
}

check(
    "stationary Wronskian",
    J.subs(stationary)
)

check(
    "stationary amplitude derivative",
    D(R).subs(stationary)
)

check(
    "stationary amplitude curvature",
    D(D(R)).subs(stationary)+f/s
)

assert (-f/s).is_negative

print("At every stationary point:")
print("R''=-F/IS<0.")
print("Every stationary point is a strict maximum.")

print("Because J is strictly decreasing,")
print("it has at most one zero.")
print("Therefore R has at most one")
print("stationary point on a connected interval.")


print("\nSTAGE 5: proportional-motion obstruction")

c = S.Symbol("c",positive=True)

proportional = {
    w:c*s,
    pw:c*ps
}

check(
    "proportional Wronskian",
    J.subs(proportional)
)

check(
    "proportional amplitude",
    R.subs(proportional)-c
)

check(
    "proportional Wronskian derivative",
    D(J).subs(proportional)+s*f
)

assert (-s*f).is_negative

print("Exact proportional motion would")
print("require J=0 throughout an interval.")
print("But Jprime=-IS*F<0.")
print("Exact proportional motion excluded.")


print("\nSTAGE 6: relative phase evolution")

# Positive IS and IW permit smooth
# principal phase coordinates.

thetaS = S.atan(ps/s)
thetaW = S.atan(pw/w)

check(
    "S phase rate",
    D(thetaS)+1
)

check(
    "W phase rate",
    D(thetaW)+1+w*f/(w**2+pw**2)
)

delta = thetaW-thetaS

check(
    "relative phase rate",
    D(delta)+w*f/(w**2+pw**2)
)

assert (
    -w*f/(w**2+pw**2)
).is_negative

print("thetaSprime=-1")
print("thetaWprime=-1-IW*F/(IW**2+pW**2)")
print("Relative phase strictly decreases.")
print("Constant relative phase excluded.")


print("\nSTAGE 7: exact phase-amplitude relation")

# The sign of the relative phase is
# the sign of the Wronskian because
# arctan is strictly increasing.

slope_difference = pw/w-ps/s

check(
    "relative slope difference",
    slope_difference-J/(s*w)
)

check(
    "amplitude-phase sign factor",
    D(R)-w*slope_difference/s
)

check(
    "phase alignment at stationary point",
    slope_difference.subs(stationary)
)

print("sign(delta)=sign(J)=sign(Rprime).")
print("At most one phase-alignment point.")
print("If alignment occurs, the relative")
print("amplitude reaches its strict maximum.")


print("\nSTAGE 8: energy balance")

ES = (s**2+ps**2)/2
EW = (w**2+pw**2)/2

check(
    "S oscillator energy conservation",
    D(ES)
)

check(
    "W oscillator energy balance",
    D(EW)+f*pw
)

check(
    "total internal oscillator balance",
    D(ES+EW)+f*pw
)

check(
    "W momentum strict decrease",
    D(pw)+w+f
)

assert (-w-f).is_negative

print("ESprime=0")
print("EWprime=-F*pW")
print("pWprime=-IW-F<0")
print("EW is not globally monotonic.")


print("\nSTAGE 9: W amplitude turning points")

check(
    "W amplitude derivative",
    D(w)-pw
)

check(
    "W amplitude concavity",
    D(D(w))+w+f
)

assert (-w-f).is_negative

print("IW''=-IW-F<0.")
print("IW is strictly concave.")
print("IW has at most one stationary point.")
print("Any such point is a strict maximum.")

check(
    "energy derivative at W turning point",
    D(EW).subs(pw,0)
)

# Allow F to vary with proper time.

fd = S.Symbol("fd",real=True)

EWsecond = (
    D(D(EW))
    +S.diff(D(EW),f)*fd
)

check(
    "energy second derivative at turning point",
    EWsecond.subs(pw,0)-f*(w+f)
)

assert (f*(w+f)).is_positive

print("At pW=0, EWprime=0.")
print("EW''=F*(IW+F)>0.")
print("Thus an IW maximum coincides")
print("with a strict EW minimum,")
print("assuming differentiable forcing.")


print("\nSTAGE 10: strict recurrence obstruction")

# The strict Lyapunov-like scalar J
# cannot return to an earlier value.
#
# This is an analytical consequence
# of Jprime<0, not a simulation result.

J_rate_certificate = reduce(D(J))
pW_rate_certificate = reduce(D(pw))

check(
    "recurrence Wronskian certificate",
    J_rate_certificate+s*f
)

check(
    "recurrence momentum certificate",
    pW_rate_certificate+w+f
)

assert J_rate_certificate.is_negative is True
assert pW_rate_certificate.is_negative is True

print("PASS: strict Wronskian negativity")
print("PASS: strict momentum negativity")

print("Both J and pW strictly decrease.")
print("No complete internal state can")
print("repeat at two distinct proper times")
print("within the positive persistent sector.")

print("Periodic trajectories confined")
print("to this sector are excluded.")

print("No global recurrence claim is made")
print("for trajectories leaving this sector.")


print("\nSTAGE 11: strengthened duration bounds")

# Since thetaWprime<-1,
# its remaining positive-sector duration
# is strictly limited by phase advance.
#
# For any two interior times:
#
# Delta sigma <
# thetaW(initial)-thetaW(final)
# < thetaW(initial)+pi/2.

alpha = S.Symbol("alpha",positive=True)

phase_rate = -1-alpha

assert (phase_rate+1).is_negative

print("thetaWprime<-1.")
print("For any two interior times,")
print("elapsed proper time is strictly")
print("less than the initial remaining")
print("positive W phase interval.")

print("A strict improvement of the")
print("supremal duration bound is not")
print("claimed without endpoint control.")


print("\nSTAGE 12: exact algebraic regressions")

cases = [
    {
        s:S.Integer(1),
        w:S.Integer(2),
        ps:S.Rational(1,3),
        pw:S.Rational(2,3),
        f:S.Rational(1,2)
    },
    {
        s:S.Integer(2),
        w:S.Integer(1),
        ps:S.Rational(-1,2),
        pw:S.Integer(0),
        f:S.Rational(3,4)
    },
    {
        s:S.Integer(3),
        w:S.Integer(2),
        ps:S.Integer(1),
        pw:S.Integer(-1),
        f:S.Rational(2,5)
    }
]

for i,point in enumerate(cases,1):

    jv = reduce(J.subs(point))
    jdv = reduce(D(J).subs(point))
    rdv = reduce(D(R).subs(point))
    ddv = reduce(D(delta).subs(point))
    pwdv = reduce(D(pw).subs(point))

    assert jdv<0
    assert ddv<0
    assert pwdv<0

    assert S.sign(jv)==S.sign(rdv)

    print(
        f"CASE {i}:",
        "J =",jv,
        "Jprime =",jdv,
        "Rprime =",rdv,
        "delta_prime =",ddv,
        "pWprime =",pwdv
    )

    if jv==0:

        rddv = reduce(
            D(D(R)).subs(point)
        )

        assert rddv<0

        print(
            "Stationary R curvature:",
            rddv
        )

    if point[pw]==0:

        ev = reduce(
            EWsecond.subs(point)
        )

        assert ev>0

        print(
            "Stationary EW curvature:",
            ev
        )

print("Regression points test reduced")
print("algebraic identities only.")
print("Full canonical admissibility")
print("is not asserted.")


print("\n===== R29DZ SUMMARY =====")
print("CANONICAL INTERNAL EQUATIONS: PASS")
print("STRICT POSITIVE-SECTOR REDUCTION: PASS")
print("EXACT WRONSKIAN EVOLUTION: PASS")
print("RELATIVE AMPLITUDE EVOLUTION: PASS")
print("STATIONARY POINT CLASSIFICATION: PASS")
print("PROPORTIONAL MOTION EXCLUSION: ANALYTICAL ARGUMENT")
print("RELATIVE PHASE MONOTONICITY: PASS")
print("PHASE-AMPLITUDE RELATION: PASS")
print("INTERNAL ENERGY BALANCE: PASS")
print("W AMPLITUDE CONCAVITY: PASS")
print("INTERNAL ENERGY TURNING POINT: PASS")
print("POSITIVE-SECTOR RECURRENCE EXCLUSION: ANALYTICAL ARGUMENT")
print("STRICT INTERIOR DURATION BOUND: ANALYTICAL ARGUMENT")
print("EXACT ALGEBRAIC REGRESSIONS: PASS")
print("FULL CANONICAL MULTIPLIER COMPATIBILITY: OPEN")
print("PERSISTENT EXISTENCE: OPEN")
print("GLOBAL DYNAMICS: OPEN")
print("PHYSICAL VALIDATION: NOT CLAIMED")
print(f"ELAPSED SECONDS: {perf_counter()-start:.3f}")

