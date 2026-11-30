import sympy as S
import runpy
import contextlib
import io
from pathlib import Path
from time import perf_counter

start = perf_counter()

print("===== CP098 R29DR =====")
print("CANONICAL POSITIVITY AND BRANCH EXCLUSION")
print("SymPy:", S.__version__)

folder = Path(__file__).parent

with contextlib.redirect_stdout(io.StringIO()):
    ns = runpy.run_path(
        str(folder / "CP098_T90C_R27U.py")
    )

u, q, P = (ns[k] for k in ("u", "q", "P"))
H, phi1 = (ns[k] for k in ("H", "phi1"))
v, W = (ns[k] for k in ("v", "W"))
IA, IS, IW = (ns[k] for k in ("IA", "IS", "IW"))
pA, pS = (ns[k] for k in ("pA", "pS"))

eta = S.diag(-1, 1, 1, 1)

def check(label, residual):
    result = S.simplify(residual)
    assert result == 0, (label, result)
    print("PASS:", label, flush=True)

print("\nSTAGE 1: canonical metric and constraint")

P2 = (P.T * eta * P)[0]
s = -(u.T * eta * u)[0]

check("timelike norm", v**2 - s)
check("canonical primary constraint",
      phi1 - (u.T * P)[0])

print("\nSTAGE 2: eliminate temporal momentum")

us = S.Matrix(list(u)[1:])
Ps = S.Matrix(list(P)[1:])

spatial_dot = us.dot(Ps)
spatial_u2 = us.dot(us)
spatial_P2 = Ps.dot(Ps)

P0_solution = -spatial_dot / u[0]

check(
    "primary constraint elimination",
    phi1.subs(P[0], P0_solution)
)

P2_reduced = P2.subs(P[0], P0_solution)

check(
    "reduced momentum norm",
    P2_reduced
    - spatial_P2
    + spatial_dot**2 / u[0]**2
)

print("\nSTAGE 3: exact sum-of-squares certificate")

cross = us.cross(Ps)
cross2 = cross.dot(cross)

check(
    "Lagrange identity",
    cross2 - spatial_u2*spatial_P2
    + spatial_dot**2
)

certificate = s*spatial_P2 + cross2

check(
    "canonical positivity certificate",
    u[0]**2 * P2_reduced - certificate
)

print("EXACT IDENTITY:")
print("u0**2 * P2 = s*|P_spatial|**2")
print("             + |u_spatial x P_spatial|**2")
print("ON phi1=0 AND s>0:")
print("P2 >= 0")
print("P2 = 0 iff P = 0")

print("\nSTAGE 4: exact rational regressions")

cases = [
    ([2, 0, 0, 0], [0, 1, 0, 0]),
    ([3, 1, 1, 0], [1, 2, 3, 0]),
    ([5, 2, 1, 1], [2, -1, 3, 0]),
    ([2, 0, 0, 0], [0, 0, 0, 0]),
]

for i, (uv, pv) in enumerate(cases, 1):
    point = dict(zip(u, map(S.Integer, uv)))
    point.update(dict(zip(P, map(S.Integer, pv))))

    assert s.subs(point) > 0

    point[P[0]] = S.simplify(
        P0_solution.subs(point)
    )

    check(
        f"case {i}: primary constraint",
        phi1.subs(point)
    )

    norm = S.simplify(P2.subs(point))
    assert norm >= 0

    check(
        f"case {i}: positivity certificate",
        (u[0]**2*P2-certificate).subs(point)
    )

    zero_momentum = all(point[p] == 0 for p in P)
    assert (norm == 0) == zero_momentum

    print(f"CASE {i}: P2 = {norm}")

print("\nSTAGE 5: canonical intersection force")

intersection = {
    IA: -S.Rational(3, 2),
    IS: S.Integer(0),
    pA: S.Integer(0),
    pS: S.Integer(0),
}

force_A = -S.diff(H, IA)
force_S = -S.diff(H, IS)

expected_A = (
    3*v/2
    + 56*v*W*P2/(961*IW)
)

check(
    "intersection IA normal force",
    force_A.subs(intersection) - expected_A
)

check(
    "intersection IS normal force",
    force_S.subs(intersection)
)

print("\nSTAGE 6: strict positivity")

vp, wp, iwp = S.symbols(
    "vp wp iwp", positive=True
)
pp = S.symbols("pp", nonnegative=True)

Qpositive = (
    3*vp/2
    + 56*vp*wp*pp/(961*iwp)
)

assert Qpositive.is_positive is True
assert (Qpositive - 3*vp/2).is_nonnegative

print("PASS: intersection force strictly positive")
print("PASS: lower bound pAdot >= 3*v/2")

print("\nSTAGE 7: persistent IS branch")

check(
    "IS coordinate evolution",
    S.diff(H, pS) - v*pS
)

check(
    "IA coordinate evolution",
    S.diff(H, pA) - v*pA
)

check(
    "IS branch normal force",
    force_S.subs(IS, 0)
    + (3+2*IA)*W/v**3
)

check(
    "unique IA root",
    (3+2*IA).subs(IA, -S.Rational(3, 2))
)

assert S.solve(3+2*IA, IA) == [
    -S.Rational(3, 2)
]

print("PERSISTENCE IMPLICATIONS:")
print("IS=0 throughout an interval")
print("=> pS=0")
print("=> IA=-3/2")
print("=> pA=0")
print("=> pAdot=0 required")
print("BUT pAdot >= 3*v/2 > 0")
print("CONTRADICTION")

print("\nSTAGE 8: surviving fixed IA branch")

fixed_A = force_A.subs(
    IA, -S.Rational(3, 2)
)

expected_fixed_A = (
    3*v/2
    + 56*v*W*P2/(961*IW)
    - 2*IS*W/v**3
)

check(
    "fixed IA normal force",
    fixed_A - expected_fixed_A
)

IS_required = (
    3*v**4/(4*W)
    + 28*v**4*P2/(961*IW)
)

check(
    "fixed IA normal-force factorization",
    expected_fixed_A
    - 2*W/v**3*(IS_required-IS)
)

IS_positive = (
    3*vp**4/(4*wp)
    + 28*vp**4*pp/(961*iwp)
)

assert IS_positive.is_positive is True

print("PASS: surviving branch requires IS > 0")
print("NECESSARY FIXED IA CONDITIONS:")
print("IA = -3/2")
print("pA = 0")
print("IS = 3*v**4/(4*W)")
print("     + 28*v**4*P2/(961*IW)")

print("\n===== R29DR SUMMARY =====")
print("CANONICAL METRIC: PASS")
print("PRIMARY CONSTRAINT REDUCTION: PASS")
print("SUM-OF-SQUARES CERTIFICATE: PASS")
print("CANONICAL P2 NONNEGATIVITY: PASS")
print("EXACT RATIONAL REGRESSIONS: PASS")
print("INTERSECTION FORCE POSITIVITY: PASS")
print("PERSISTENT IS BRANCH EXCLUSION: PASS")
print("FIXED IA NECESSARY CONDITIONS: PASS")
print("FIXED IA PERSISTENT EXISTENCE: OPEN")
print("PHYSICAL VALIDATION: NOT CLAIMED")
print("ELAPSED SECONDS:", round(perf_counter()-start, 3))
