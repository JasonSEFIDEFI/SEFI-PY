import sympy as S
import runpy
import contextlib
import io
from pathlib import Path
from time import perf_counter

start = perf_counter()

print("=== CP098-T90C-R29BO ===", flush=True)
print("INDEPENDENT RECONSTRUCTION", flush=True)

folder = Path(__file__).parent

with contextlib.redirect_stdout(io.StringIO()):
    ns = runpy.run_path(
        str(folder / "CP098_T90C_R27U.py")
    )

u, q, P, p0, p1 = (
    ns[k] for k in ("u", "q", "P", "p0", "p1")
)

H, B, phi1, phi2 = (
    ns[k] for k in ("H", "B", "phi1", "phi2")
)

IA, IS, IW, pA, pS, pW = (
    ns[k]
    for k in ("IA", "IS", "IW", "pA", "pS", "pW")
)

pairs = (
    list(zip(u, p1))
    + list(zip(q, P))
    + [(IA, pA), (IS, pS), (IW, pW)]
)

assert len(pairs) == 11

w = S.symbols("w", real=True, nonzero=True)
rho, z, b = S.symbols("rho z b", real=True)

ISv = 12/w**2 + S.Rational(448, 961)*rho**2

Mv = 1 + (
    S.Rational(9, 4) + ISv**2 + 1 + b**2
)/2

point = {}

for vec, values in (
    (u, [2, 0, 0, 0]),
    (q, [0, w, 0, 0]),
    (P, [0, 0, rho, 0]),
    (p1, [0, 0, z, 0]),
    (p0, [
        2*w**2*rho**2/31-Mv,
        -8*w*rho*z/31,
        0, 0
    ])
):
    point.update(zip(vec, map(S.sympify, values)))

point.update({
    IA: -S.Rational(3, 2),
    IS: ISv,
    IW: S.Integer(1),
    pA: S.Integer(0),
    pS: S.Integer(0),
    pW: b
})

def at(expr):
    return S.cancel(expr.subs(point))

def bracket_at(f, g):
    result = S.Integer(0)

    for x, p in pairs:
        result += (
            at(S.diff(f, x))*at(S.diff(g, p))
            - at(S.diff(f, p))*at(S.diff(g, x))
        )

    return S.factor(S.cancel(result))

print("STAGE 1: verify family", flush=True)

for name in ("phi1", "phi2", "chi", "psi", "B"):
    assert at(ns[name]) == 0, (
        "STOP: family constraint failed", name
    )

print("PASS: family constraints", flush=True)

print("STAGE 2: construct canonical D", flush=True)

D = bracket_at(B, H)
print("D =", D, flush=True)

print("STAGE 3: primary generator actions", flush=True)

# phi1 generates delta(q)=u and delta(p1)=-P.
# phi2 generates delta(q)=q and delta(P)=-P.
# These actions are taken before restricted-family substitution.

def action_phi1(f):
    return sum(
        S.diff(f, q[i])*u[i]
        - S.diff(f, p1[i])*P[i]
        for i in range(4)
    )

def action_phi2(f):
    return sum(
        S.diff(f, q[i])*q[i]
        - S.diff(f, P[i])*P[i]
        for i in range(4)
    )

def jacobi_D_phi(action, label):
    first = action(B)
    second = action(H)

    # {{B,H},phi} =
    # {{B,phi},H} + {B,{H,phi}}
    result = bracket_at(first, H) + bracket_at(B, second)

    result = S.factor(S.cancel(result))
    print(label, "=", result, flush=True)
    return result

print("STAGE 4: Jacobi reconstruction", flush=True)

K1 = jacobi_D_phi(action_phi1, "{D,phi1}")
K2 = jacobi_D_phi(action_phi2, "{D,phi2}")

assert K1 == 0, "STOP: {D,phi1} nonzero"

print("PASS: {D,phi1}=0 on restricted family")
print("{D,phi2} =", K2, flush=True)

print("R29BO RECONSTRUCTION COMPLETE")
print("D-BRACKET WITH PHI1: VERIFIED ZERO")
print("D-BRACKET WITH PHI2: REPORTED")
print("D-PRESERVATION: NOT YET CLASSIFIED")
print("FULL DIRAC CLOSURE: OPEN")
print("PHYSICAL VALIDATION: NOT CLAIMED")
print(
    "ELAPSED SECONDS =",
    round(perf_counter()-start, 3),
    flush=True
)
