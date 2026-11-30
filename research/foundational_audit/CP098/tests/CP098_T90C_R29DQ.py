"""
CP098 R29DQ
Exact internal Hamiltonian evolution.

Differentiate before imposing branch restrictions.
Establish necessary persistent-sector conditions.
No physical interpretation assumed.
"""

import sympy as S
import runpy
import contextlib
import io

from pathlib import Path
from time import perf_counter

start = perf_counter()

print("===== CP098 R29DQ =====")
print("EXACT INTERNAL HAMILTONIAN EVOLUTION")
print("SymPy:", S.__version__)


def reduce(expr):
    return S.factor(S.cancel(expr))


def check(label, residual):

    result = reduce(residual)

    if result != 0:
        raise AssertionError(
            f"{label}: {result}"
        )

    print("PASS:", label, flush=True)


print("\nSTAGE 1: canonical source reconstruction")

folder = Path(__file__).parent

with contextlib.redirect_stdout(io.StringIO()):

    ns = runpy.run_path(
        str(folder/"CP098_T90C_R27U.py")
    )

H = ns["H"]

u,q,P = (
    ns[k] for k in ("u","q","P")
)

IA,IS,IW,pA,pS,pW = (
    ns[k] for k in
    ("IA","IS","IW","pA","pS","pW")
)

A,C,v,W = (
    ns[k] for k in ("A","C","v","W")
)

phi1,phi2 = ns["phi1"],ns["phi2"]

eta = S.diag(-1,1,1,1)

P2 = (P.T*eta*P)[0]

I = S.Matrix([IA,IS,IW])

pI = S.Matrix([pA,pS,pW])

a,l = S.symbols(
    "lambda1 lambda2",real=True
)

HT = H+a*phi1+l*phi2

K = 2+IA+S.Rational(3,2)*IA**2

check("internal A factorization",
      A-(3+2*IA)*IS)

check("internal C factorization",
      C-K*IW)


print("\nSTAGE 2: exact internal coordinate rates")

Idot = S.Matrix([
    S.diff(HT,p) for p in pI
])

for i,name in enumerate(["IA","IS","IW"]):

    check(
        f"{name} coordinate rate",
        Idot[i]-v*pI[i]
    )

print("Idot = v*pI")


print("\nSTAGE 3: exact internal momentum rates")

pdot = S.Matrix([
    -S.diff(HT,x) for x in I
])

expected = S.Matrix([
    -v*IA
    -2*IS*W/v**3
    -v*W*P2*(1+3*IA)*IW/(4*C**2),

    -v*IS
    -(3+2*IA)*W/v**3,

    -v*IW
    -v*W*P2*K/(4*C**2)
])

for i,name in enumerate(["pA","pS","pW"]):

    check(
        f"{name} momentum rate",
        pdot[i]-expected[i]
    )

    print(name+"dot =",reduce(pdot[i]))


print("\nSTAGE 4: primary multiplier independence")

for i in range(3):

    for multiplier in [a,l]:

        check(
            f"coordinate rate {i}, multiplier {multiplier}",
            S.diff(Idot[i],multiplier)
        )

        check(
            f"momentum rate {i}, multiplier {multiplier}",
            S.diff(pdot[i],multiplier)
        )


print("\nSTAGE 5: fixed IA branch")

fixed_A = {
    IA:-S.Rational(3,2),
    pA:0
}

check(
    "fixed IA coordinate rate",
    Idot[0].subs(fixed_A)
)

QA = (
    3*v/2
    -2*IS*W/v**3
    +56*v*W*P2/(961*IW)
)

check(
    "fixed IA normal force",
    pdot[0].subs(fixed_A)-QA
)

print("FIXED IA PERSISTENCE REQUIRES:")
print("IA=-3/2")
print("pA=0")
print("QA=0")


print("\nSTAGE 6: fixed IS branch")

fixed_S = {IS:0,pS:0}

check(
    "fixed IS coordinate rate",
    Idot[1].subs(fixed_S)
)

check(
    "fixed IS normal force",
    pdot[1].subs(fixed_S)
    +(3+2*IA)*W/v**3
)

print("FIXED IS PERSISTENCE REQUIRES:")
print("IS=0")
print("pS=0")
print("(3+2*IA)*W/v**3=0")

print("ON v>0 AND W>0:")
print("IA=-3/2 IS NECESSARY")


print("\nSTAGE 7: intersection normal force")

intersection = {
    IA:-S.Rational(3,2),
    IS:0,
    pA:0,
    pS:0
}

check(
    "intersection IA normal force",
    pdot[0].subs(intersection)
    -3*v/2
    -56*v*W*P2/(961*IW)
)

check(
    "intersection IS normal force",
    pdot[1].subs(intersection)
)

print("INTERSECTION NORMAL FORCE:")
print("pAdot = 3*v/2 + 56*v*W*P2/(961*IW)")

print("POSITIVITY DOMAIN AUDIT DEFERRED")


print("\nSTAGE 8: abstract positivity certificate")

vp,wp,iwp = S.symbols(
    "vp wp iwp",positive=True
)

pp = S.Symbol("pp",nonnegative=True)

normal = (
    3*vp/2
    +56*vp*wp*pp/(961*iwp)
)

assert normal.is_positive is True

print("ABSTRACT POSITIVITY: PASS")

print("REQUIRES:")
print("v>0, W>0, IW>0, P2>=0")

print("CANONICAL P2 NONNEGATIVITY:")
print("NOT YET INDEPENDENTLY AUDITED")


print("\n===== R29DQ SUMMARY =====")
print("INTERNAL COORDINATE RATES: PASS")
print("INTERNAL MOMENTUM RATES: PASS")
print("PRIMARY MULTIPLIER INDEPENDENCE: PASS")
print("FIXED IA NORMAL FORCE: PASS")
print("FIXED IS NORMAL FORCE: PASS")
print("INTERSECTION NORMAL FORCE: PASS")
print("CONDITIONAL POSITIVITY: PASS")
print("FULL PERSISTENT SECTOR CLASSIFICATION: OPEN")
print("PHYSICAL VALIDATION: NOT CLAIMED")
print(f"ELAPSED SECONDS: {perf_counter()-start:.3f}")

