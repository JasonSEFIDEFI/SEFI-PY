"""
CP098 R29DT

Internal comparison theorem and monotonicity.

Investigate exact coupled internal dynamics
on the necessary fixed-IA persistent branch.

Domain:
v > 0, W > 0, IW > 0, IS > 0,
P2 >= 0 on the canonical primary surface.

No physical validation claimed.
"""

import sympy as S
import runpy
import contextlib
import io

from pathlib import Path
from time import perf_counter

start = perf_counter()

print("===== CP098 R29DT =====")
print("INTERNAL COMPARISON AND MONOTONICITY")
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

phi1,phi2 = ns["phi1"],ns["phi2"]

P = ns["P"]

eta = S.diag(-1,1,1,1)

P2 = (P.T*eta*P)[0]

a,l = S.symbols("lambda1 lambda2",real=True)

HT = H+a*phi1+l*phi2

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


print("\nSTAGE 1: canonical branch reconstruction")

check(
    "fixed IA coupling",
    C.subs(fixed_A)-31*IW/8
)

Sdot = S.diff(HT,pS).subs(fixed_A)
Wdot = S.diff(HT,pW).subs(fixed_A)

pSdot = (-S.diff(HT,IS)).subs(fixed_A)
pWdot = (-S.diff(HT,IW)).subs(fixed_A)

check("IS rate",Sdot-v*pS)
check("IW rate",Wdot-v*pW)
check("pS rate",pSdot+v*IS)

check(
    "pW rate",
    pWdot+v*IW+2*v*W*P2/(31*IW**2)
)

for rate in (Sdot,Wdot,pSdot,pWdot):

    for multiplier in (a,l):

        check(
            "primary multiplier independence",
            S.diff(rate,multiplier)
        )


print("\nSTAGE 2: normalized proper-time system")

F = 2*W*P2/(31*IW**2)

coords = [IS,IW,pS,pW]

rates = S.Matrix([
    pS,
    pW,
    -IS,
    -IW-F
])

canonical_rates = S.Matrix([
    Sdot,Wdot,pSdot,pWdot
])/v

for i,residual in enumerate(
    canonical_rates-rates
):

    check(f"proper-time rate {i}",residual)

print("IS' = pS")
print("pS' = -IS")
print("IW' = pW")
print("pW' = -IW-F")
print("F = 2*W*P2/(31*IW**2)")


print("\nSTAGE 3: positivity and strict concavity")

wp,iwp,isp = S.symbols(
    "wp iwp isp",positive=True
)

pp = S.Symbol("pp",nonnegative=True)

Fp = 2*wp*pp/(31*iwp**2)

assert Fp.is_nonnegative is True
assert (-iwp-Fp).is_negative is True

print("PASS: F >= 0")
print("PASS: IW'' <= -IW < 0")
print("PASS: pW strictly decreases")

pp_strict = S.Symbol("pp_strict",positive=True)

assert Fp.subs(pp,pp_strict).is_positive

print("PASS: strict forcing when P2 > 0")


print("\nSTAGE 4: internal energy identities")

def derivative(expr):

    return sum(
        S.diff(expr,x)*rate
        for x,rate in zip(coords,rates)
    )

ES = (IS**2+pS**2)/2
EW = (IW**2+pW**2)/2

check(
    "IS oscillator energy conservation",
    derivative(ES)
)

check(
    "IW oscillator energy balance",
    derivative(EW)+F*pW
)

check(
    "total internal oscillator energy balance",
    derivative(ES+EW)+F*pW
)

print("ES' = 0")
print("EW' = -F*pW")
print("EW is not globally monotonic")
print("Its sign of change depends on pW")


print("\nSTAGE 5: internal Wronskian identity")

J = IS*pW-IW*pS

check(
    "internal Wronskian derivative",
    derivative(J)+IS*F
)

assert (-isp*Fp).is_nonpositive

assert (
    -isp*Fp.subs(pp,pp_strict)
).is_negative

print("J = IS*pW-IW*pS")
print("J' = -IS*F <= 0")
print("Strict decrease wherever P2 > 0")


print("\nSTAGE 6: internal coordinate ratio")

R = IW/IS

check(
    "ratio first derivative",
    derivative(R)-J/IS**2
)

check(
    "weighted ratio derivative",
    IS**2*derivative(R)-J
)

check(
    "weighted ratio monotonicity",
    derivative(IS**2*derivative(R))+IS*F
)

print("R = IW/IS")
print("R' = J/IS**2")
print("(IS**2*R')' = -IS*F <= 0")

print("Since J is nonincreasing,")
print("R cannot change from decreasing")
print("to increasing on the positive branch.")


print("\nSTAGE 7: phase-angle monotonicity")

# The derivative of atan2(pW,IW) is
# (IW*pW' - pW*IW')/(IW**2+pW**2).
# IW > 0 permits a continuous angle in
# (-pi/2, pi/2).

angle_rate = (
    IW*rates[3]-pW*rates[1]
)/(IW**2+pW**2)

expected_angle = (
    -1-IW*F/(IW**2+pW**2)
)

check(
    "IW phase-angle rate",
    angle_rate-expected_angle
)

angle_correction = (
    iwp*Fp/(iwp**2+pW**2)
)

assert angle_correction.is_nonnegative

check(
    "IS phase-angle rate",
    (IS*rates[2]-pS*rates[0])
    /(IS**2+pS**2)+1
)

print("thetaW = atan2(pW,IW)")
print("thetaW' = -1-IW*F/(IW**2+pW**2)")
print("thetaW' <= -1")
print("thetaS' = -1")

print("ANALYTICAL CONSEQUENCE:")
print("While IW > 0, thetaW lies in")
print("(-pi/2,pi/2).")
print("The remaining positive proper-time")
print("duration cannot exceed")
print("thetaW(initial)+pi/2.")


print("\nSTAGE 8: harmonic comparison kernel")

t,r = S.symbols("t r",real=True)

kernel = S.sin(t-r)

check(
    "comparison kernel equation",
    S.diff(kernel,t,2)+kernel
)

check(
    "comparison kernel diagonal value",
    kernel.subs(t,r)
)

check(
    "comparison kernel diagonal derivative",
    S.diff(kernel,t).subs(t,r)-1
)

w0,p0 = S.symbols("w0 p0",real=True)

homogeneous = w0*S.cos(t)+p0*S.sin(t)

check(
    "homogeneous comparison equation",
    S.diff(homogeneous,t,2)+homogeneous
)

check(
    "homogeneous initial coordinate",
    homogeneous.subs(t,0)-w0
)

check(
    "homogeneous initial momentum",
    S.diff(homogeneous,t).subs(t,0)-p0
)

forcing = S.Function("forcing")

integral = S.Integral(
    S.sin(t-r)*forcing(r),
    (r,0,t)
)

comparison = homogeneous-integral

check(
    "Duhamel forced oscillator equation",
    S.diff(comparison,t,2)
    +comparison+forcing(t)
)

check(
    "Duhamel initial coordinate",
    comparison.subs(t,0).doit()-w0
)

check(
    "Duhamel initial momentum",
    S.diff(comparison,t).subs(t,0).doit()-p0
)

print("EXACT COMPARISON REPRESENTATION:")
print("IW(t) = IW0*cos(t)+pW0*sin(t)")
print("        - integral_0^t sin(t-r)*F(r) dr")
print("For 0 <= t <= pi, the kernel")
print("is nonnegative throughout integration.")
print("Therefore IW(t) <= homogeneous(t).")


print("\nSTAGE 9: positive duration bound")

# For w0 > 0, let
# theta0 = atan2(p0,w0).
# The first positive zero of the homogeneous
# comparison is T = theta0 + pi/2.

theta = S.Symbol("theta",real=True)
amplitude = S.Symbol("amplitude",positive=True)

phase_solution = homogeneous.subs({
    w0:amplitude*S.cos(theta),
    p0:amplitude*S.sin(theta)
})

check(
    "phase representation",
    S.trigsimp(
        phase_solution-amplitude*S.cos(t-theta)
    )
)

T = theta+S.pi/2

check(
    "first positive comparison zero",
    phase_solution.subs(t,T)
)

check(
    "comparison zero derivative",
    S.diff(phase_solution,t).subs(t,T)
    +amplitude
)

print("T_W = pi/2 + atan2(pW0,IW0)")
print("0 < T_W < pi")
print("An admissible positive IW solution")
print("cannot extend through T_W.")

print("Similarly, from R29DS:")
print("T_S = pi/2 + atan2(pS0,IS0)")

print("Combined forward duration bound:")
print("T <= min(T_S,T_W)")
print("This is an upper bound,")
print("not an existence guarantee.")


print("\nSTAGE 10: exact manufactured regressions")

# Test the Duhamel representation with
# constant nonnegative forcing.
# These are reduced ODE regressions,
# not full canonical trajectory witnesses.

k = S.Symbol("k",nonnegative=True)

constant_solution = (
    (w0+k)*S.cos(t)
    +p0*S.sin(t)-k
)

check(
    "constant-forcing exact equation",
    S.diff(constant_solution,t,2)
    +constant_solution+k
)

check(
    "constant-forcing initial coordinate",
    constant_solution.subs(t,0)-w0
)

check(
    "constant-forcing initial momentum",
    S.diff(constant_solution,t).subs(t,0)-p0
)

check(
    "constant-forcing comparison defect",
    constant_solution-homogeneous
    +k*(1-S.cos(t))
)

for kval in (
    S.Integer(0),
    S.Rational(1,2),
    S.Integer(2)
):

    exact = constant_solution.subs({
        w0:1,
        p0:0,
        k:kval
    })

    for angle in (
        0,S.pi/6,S.pi/4,S.pi/2
    ):

        gap = S.simplify(
            S.cos(angle)-exact.subs(t,angle)
        )

        assert gap.is_nonnegative is True

        print(
            "FORCING:",kval,
            "TIME:",angle,
            "COMPARISON GAP:",gap
        )

    endpoint = S.simplify(
        exact.subs(t,S.pi/2)
    )

    assert endpoint == -kval

    if kval>0:
        assert endpoint.is_negative


print("\n===== R29DT SUMMARY =====")
print("CANONICAL INTERNAL DYNAMICS: PASS")
print("PROPER-TIME REDUCTION: PASS")
print("STRICT IW CONCAVITY: PASS")
print("INTERNAL ENERGY BALANCE: PASS")
print("WRONSKIAN MONOTONICITY: PASS")
print("INTERNAL RATIO IDENTITY: PASS")
print("PHASE-ANGLE MONOTONICITY: PASS")
print("DUHAMEL COMPARISON IDENTITY: PASS")
print("FORWARD DURATION BOUND: ANALYTICAL ARGUMENT")
print("EXACT MANUFACTURED REGRESSIONS: PASS")
print("LOCAL PERSISTENT EXISTENCE: OPEN")
print("PHYSICAL VALIDATION: NOT CLAIMED")
print(f"ELAPSED SECONDS: {perf_counter()-start:.3f}")

