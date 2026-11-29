import sympy as S
from pathlib import Path
from time import perf_counter
import hashlib
import contextlib
import io
import runpy

start = perf_counter()

print("=== CP098-T90C-R29CO ===")
print("INTERNAL LEGENDRE RANK AND Q NECESSITY")

folder = Path(__file__).parent

print("\nSTAGE 1: recover historical Legendre source")

source = folder / "CP098_T90C_R26A.py"
text = source.read_text()

print("SOURCE =", source.name)
print("SHA256 =", hashlib.sha256(
    source.read_bytes()
).hexdigest())

for i, line in enumerate(text.splitlines(), 1):
    print(f"{i:4}: {line}")

print("PASS: historical source recovered")

print("\nSTAGE 2: independent internal action")

v = S.Symbol("v", positive=True)

IA, IS, IW = S.symbols(
    "IA IS IW", real=True
)

a, s, w = S.symbols(
    "a s w", real=True
)

pA, pS, pW = S.symbols(
    "pA pS pW", real=True
)

hA, hS, hW = S.symbols(
    "hA hS hW", positive=True
)

kA, kS, kW = S.symbols(
    "kA kS kW", real=True
)

I = S.Matrix([IA, IS, IW])
vel = S.Matrix([a, s, w])
p = S.Matrix([pA, pS, pW])

G = S.diag(hA, hS, hW)
K = S.diag(kA, kS, kW)

L = (
    (vel.T*G*vel)[0]/(2*v)
    -v*(I.T*K*I)[0]/2
)

mom = S.Matrix([
    S.diff(L, x) for x in vel
])

assert mom == G*vel/v

print("L_internal =", L)
print("Momentum map =", mom)
print("PASS: exact internal momentum map")

print("\nSTAGE 3: internal Legendre rank")

Hess = S.hessian(L, list(vel))

assert Hess == G/v

det = S.factor(Hess.det())

assert det == hA*hS*hW/v**3
assert det.is_positive
assert Hess.rank() == 3

print("Hessian =", Hess)
print("Determinant =", det)
print("Rank =", Hess.rank())
print("Nullity =", 3-Hess.rank())

print("PASS: internal Legendre map invertible")

print("\nSTAGE 4: inverse momentum map")

inverse = v*G.inv()*p

mapping = dict(zip(vel, inverse))

residual = (
    mom.subs(mapping, simultaneous=True)-p
).applyfunc(S.cancel)

assert residual == S.zeros(3, 1)

Hinternal = S.factor(
    (p.T*inverse)[0]
    -L.subs(mapping, simultaneous=True)
)

expected = v*(
    (p.T*G.inv()*p)[0]
    +(I.T*K*I)[0]
)/2

assert S.cancel(Hinternal-expected) == 0

print("Inverse map =", inverse)
print("H_internal =", Hinternal)
print("PASS: exact Legendre transformation")

print("\nSTAGE 5: reconstruct Q")

W = S.Symbol("W", positive=True)
P2 = S.Symbol("P2", nonnegative=True)

A = (3+2*IA)*IS
C = (2+IA+S.Rational(3,2)*IA**2)*IW

H = (
    Hinternal
    +A*W/v**3
    -v*W*P2/(4*C)
)

IAdot = S.diff(H, pA)
pAdot = -S.diff(H, IA)

assert S.cancel(IAdot-v*pA/hA) == 0

root = -S.Rational(3,2)

Q = S.factor(pAdot.subs(IA, root))

expected_Q = (
    S.Rational(3,2)*v*kA
    +56*v*W*P2/(961*IW)
    -2*IS*W/v**3
)

assert S.cancel(Q-expected_Q) == 0

print("IA_dot =", IAdot)
print("pA_dot =", pAdot)
print("Q =", Q)

print("PASS: historical Q independently derived")

print("\nSTAGE 6: canonical primary multipliers")

with contextlib.redirect_stdout(io.StringIO()):
    ns = runpy.run_path(
        str(folder/"CP098_T90C_R27U.py")
    )

phi1 = ns["phi1"]
phi2 = ns["phi2"]

for name in ("IA", "IS", "IW",
             "pA", "pS", "pW"):

    symbol = ns[name]

    assert S.diff(phi1, symbol) == 0
    assert S.diff(phi2, symbol) == 0

print("PASS: both primary constraints")
print("      independent of internal variables")

canonical_H = ns["H"]

canonical_IAdot = S.diff(
    canonical_H, ns["pA"]
)

canonical_pAdot = -S.diff(
    canonical_H, ns["IA"]
)

assert S.cancel(
    canonical_IAdot
    -ns["v"]*ns["pA"]
) == 0

assert S.cancel(
    canonical_pAdot.subs(ns["IA"], root)
    -ns["Q"]
) == 0

print("PASS: canonical Q identity")
print("PASS: internal equations unaffected")
print("      by the two primary multipliers")

print("\nSTAGE 7: fixed-branch necessity")

assert IAdot.subs(pA, 0) == 0

vdot = S.Symbol("vdot", real=True)

IA_ddot = (
    vdot*pA+v*pAdot
)/hA

branch = {
    IA: root,
    pA: 0
}

assert S.cancel(
    IA_ddot.subs(branch, simultaneous=True)
    -v*Q/hA
) == 0

print("Fixed branch: IA = -3/2, pA = 0")
print("IA_ddot on branch =", v*Q/hA)

print("PASS: Q=0 necessary for fixed-branch")
print("      preservation")

print("\nSTAGE 8: nonstationary internal data")

example = {
    IA: root,
    IS: 1,
    IW: 1,
    v: 2,
    W: 1,
    P2: 1,
    kA: 1,
    hA: 1,
    pA: 1
}

rate = S.cancel(IAdot.subs(example))
force = S.cancel(pAdot.subs(example))

assert rate != 0
assert force != 0

print("Example IA_dot =", rate)
print("Example pA_dot =", force)

print("PASS: regular internal Legendre data")
print("      permit nonzero internal momentum")
print("LIMIT: not a full Dirac-admissible witness")

print("\n===== R29CO SUMMARY =====")
print("HISTORICAL LEGENDRE SOURCE: RECOVERED")
print("INTERNAL MOMENTUM MAP: PASS")
print("INTERNAL HESSIAN RANK: THREE")
print("INTERNAL HESSIAN NULLITY: ZERO")
print("INVERSE LEGENDRE MAP: PASS")
print("INTERNAL HAMILTONIAN: PASS")
print("CANONICAL Q IDENTITY: PASS")
print("PRIMARY MULTIPLIER INDEPENDENCE: PASS")
print("FIXED-BRANCH Q NECESSITY: PASS")
print("INTERNAL PRIMARY DEGENERACY: ABSENT")
print("UNIVERSAL SECONDARY NECESSITY: OPEN")
print("ORIGINAL ACTION EQUIVALENCE: OPEN")
print("UNRESTRICTED DIRAC CLOSURE: OPEN")
print("PREVIOUS OBSTRUCTION THEOREM: PRESERVED")
print("PHYSICAL VALIDATION: NOT CLAIMED")
print("ELAPSED SECONDS:",
      round(perf_counter()-start, 3))
