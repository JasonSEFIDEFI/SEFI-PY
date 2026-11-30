"""
CP098 R29DS

Persistent degeneracy branch reduction and
exact internal oscillator invariant.

Domain:
v > 0, W > 0, IW > 0,
canonical primary constraints.

No physical interpretation assumed.
"""

import sympy as S
import runpy
import contextlib
import io

from pathlib import Path
from time import perf_counter

start = perf_counter()

print("===== CP098 R29DS =====")
print("PERSISTENT BRANCH REDUCTION")
print("SymPy:", S.__version__)

folder = Path(__file__).parent

with contextlib.redirect_stdout(io.StringIO()):
    ns = runpy.run_path(
        str(folder/"CP098_T90C_R27U.py")
    )

H,A,C,v,W = (
    ns[k] for k in ("H","A","C","v","W")
)

IA,IS,IW,pA,pS,pW = (
    ns[k] for k in
    ("IA","IS","IW","pA","pS","pW")
)

P = ns["P"]

phi1,phi2 = ns["phi1"],ns["phi2"]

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


print("\nSTAGE 1: degeneracy factorization")

g = 2*A*W/v**3

check(
    "exact degeneracy factorization",
    g-2*W*(3+2*IA)*IS/v**3
)

vp,wp = S.symbols("vp wp",positive=True)

assert (2*wp/vp**3).is_positive

print("ON THE ADMISSIBLE DOMAIN:")
print("g=0 iff (3+2*IA)*IS=0")


print("\nSTAGE 2: persistent branch exclusion inputs")

IA_dot = S.diff(HT,pA)
IS_dot = S.diff(HT,pS)

pA_dot = -S.diff(HT,IA)
pS_dot = -S.diff(HT,IS)

check("IA coordinate rate",IA_dot-v*pA)
check("IS coordinate rate",IS_dot-v*pS)

check(
    "IS zero-branch force",
    pS_dot.subs(IS,0)
    +(3+2*IA)*W/v**3
)

intersection = {
    IA:-S.Rational(3,2),
    IS:S.Integer(0),
    pA:S.Integer(0),
    pS:S.Integer(0)
}

check(
    "intersection normal force",
    pA_dot.subs(intersection)
    -3*v/2
    -56*v*W*P2/(961*IW)
)

iwp = S.Symbol("iwp",positive=True)
pp = S.Symbol("pp",nonnegative=True)

normal = 3*vp/2+56*vp*wp*pp/(961*iwp)

assert normal.is_positive

print("PASS: strict intersection obstruction")

print("\nANALYTICAL BRANCH ARGUMENT:")
print("Assume g=0 on an open interval.")
print("Assume IA differs from -3/2 at a point.")
print("Continuity gives a neighborhood with")
print("3+2*IA nonzero.")
print("Degeneracy then forces IS=0 there.")
print("The internal equations exclude this.")
print("Therefore IA=-3/2 throughout.")
print("Consequently pA=0 throughout.")
print("This argument does not require analyticity.")
print("P2 nonnegativity inherited from R29DR.")


print("\nSTAGE 3: surviving branch normal force")

IS_required = (
    3*v**4/(4*W)
    +28*v**4*P2/(961*IW)
)

check(
    "fixed IA normal-force factorization",
    pA_dot.subs(fixed_A)
    -2*W/v**3*(IS_required-IS)
)

IS_positive = (
    3*vp**4/(4*wp)
    +28*vp**4*pp/(961*iwp)
)

assert IS_positive.is_positive

print("PASS: persistent branch requires IS>0")


print("\nSTAGE 4: exact reduced internal dynamics")

IS_rate = IS_dot.subs(fixed_A)
pS_rate = pS_dot.subs(fixed_A)

check("reduced IS rate",IS_rate-v*pS)

check("reduced pS rate",pS_rate+v*IS)

for multiplier in (a,l):

    check(
        "IS rate multiplier independence",
        S.diff(IS_rate,multiplier)
    )

    check(
        "pS rate multiplier independence",
        S.diff(pS_rate,multiplier)
    )


print("\nSTAGE 5: exact oscillator invariant")

ES = (IS**2+pS**2)/2

ES_rate = (
    S.diff(ES,IS)*IS_rate
    +S.diff(ES,pS)*pS_rate
)

check("internal oscillator conservation",ES_rate)

ES_full_rate = (
    S.diff(ES,IS)*IS_dot
    +S.diff(ES,pS)*pS_dot
)

check(
    "unrestricted invariant defect",
    ES_full_rate
    +(3+2*IA)*W*pS/v**3
)

print("ES = (IS**2+pS**2)/2")
print("ESdot = 0 on the fixed IA branch")


print("\nSTAGE 6: proper-time oscillator")

sigma = S.Symbol("sigma",real=True)

S0,pS0 = S.symbols("S0 pS0",real=True)

S_exact = (
    S0*S.cos(sigma)
    +pS0*S.sin(sigma)
)

pS_exact = (
    pS0*S.cos(sigma)
    -S0*S.sin(sigma)
)

check(
    "proper-time IS equation",
    S.diff(S_exact,sigma)-pS_exact
)

check(
    "proper-time pS equation",
    S.diff(pS_exact,sigma)+S_exact
)

check(
    "proper-time initial IS",
    S_exact.subs(sigma,0)-S0
)

check(
    "proper-time initial pS",
    pS_exact.subs(sigma,0)-pS0
)

check(
    "exact solution norm conservation",
    S.trigsimp(
        S_exact**2+pS_exact**2-S0**2-pS0**2
    )
)

print("d sigma / d tau = v")
print("IS(sigma) = S0*cos(sigma)+pS0*sin(sigma)")
print("pS(sigma) = pS0*cos(sigma)-S0*sin(sigma)")


print("\nSTAGE 7: phase rotation certificate")

R = S.Matrix([
    [S.cos(sigma), S.sin(sigma)],
    [-S.sin(sigma), S.cos(sigma)]
])

J = S.Matrix([
    [0,1],
    [-1,0]
])

for residual in R.T*R-S.eye(2):
    check("rotation orthogonality",S.trigsimp(residual))

check(
    "rotation determinant",
    S.trigsimp(R.det()-1)
)

for residual in S.diff(R,sigma)-J*R:
    check("rotation generator",residual)

for residual in R.subs(sigma,S.pi)+S.eye(2):
    check("half-period sign reversal",residual)

print("PASS: every nonzero oscillator reverses sign")
print("after proper-time increment pi")


print("\nSTAGE 8: positive-branch duration obstruction")

S0p = S.Symbol("S0p",positive=True)

assert (-S0p).is_negative

check(
    "half-period IS sign reversal",
    S_exact.subs(sigma,S.pi)+S0
)

check(
    "full-period recurrence",
    S_exact.subs(sigma,2*S.pi)-S0
)

print("Persistent branch requires IS>0.")
print("A nonzero harmonic oscillator cannot")
print("remain positive for a proper-time")
print("interval longer than pi.")
print("Every connected positivity interval")
print("has length pi in normalized units.")
print("An admissible persistent trajectory")
print("must lie inside such an interval.")
print("Local persistent existence is not excluded.")


print("\nSTAGE 9: exact regression")

cases = [
    (S.Integer(1),S.Integer(0)),
    (S.Integer(1),S.Integer(2)),
    (S.Integer(3),S.Integer(-4)),
    (S.Rational(3,2),S.Rational(5,7))
]

for i,(sv,pv) in enumerate(cases,1):

    point = {S0:sv,pS0:pv}

    initial_energy = (sv**2+pv**2)/2

    for angle in (
        0,S.pi/6,S.pi/2,S.pi,2*S.pi
    ):

        value_S = S_exact.subs(point).subs(sigma,angle)
        value_p = pS_exact.subs(point).subs(sigma,angle)

        check(
            f"case {i}: energy at {angle}",
            (value_S**2+value_p**2)/2-initial_energy
        )

    assert sv>0

    assert S_exact.subs(point).subs(sigma,S.pi)<0


print("\n===== R29DS SUMMARY =====")
print("DEGENERACY FACTORIZATION: PASS")
print("BRANCH EXCLUSION INPUTS: PASS")
print("CONTINUOUS BRANCH REDUCTION: ANALYTICAL ARGUMENT")
print("FIXED IA NORMAL FORCE: PASS")
print("REDUCED INTERNAL DYNAMICS: PASS")
print("EXACT OSCILLATOR INVARIANT: PASS")
print("PROPER-TIME SOLUTION: PASS")
print("PHASE ROTATION CERTIFICATE: PASS")
print("HALF-PERIOD SIGN REVERSAL: PASS")
print("POSITIVE-BRANCH DURATION OBSTRUCTION: PASS")
print("EXACT REGRESSIONS: PASS")
print("LOCAL PERSISTENT EXISTENCE: OPEN")
print("PHYSICAL VALIDATION: NOT CLAIMED")
print(f"ELAPSED SECONDS: {perf_counter()-start:.3f}")

