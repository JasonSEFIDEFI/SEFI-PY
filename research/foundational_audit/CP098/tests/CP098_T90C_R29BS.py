import sympy as S
from pathlib import Path
from time import perf_counter

start = perf_counter()

print("=== CP098-T90C-R29BS ===", flush=True)
print("EXACT SECOND HAMILTONIAN DERIVATIVE", flush=True)

folder = Path(__file__).parent
path = folder / "CP098_T90C_R29BO.py"
source = path.read_text()

marker = 'print("STAGE 1: verify family"'
assert source.count(marker) == 1

env = {
    "__name__": "r29bs_definitions",
    "__file__": str(path)
}

exec(
    compile(source.split(marker)[0], str(path), "exec"),
    env
)

ns = env["ns"]
pairs = env["pairs"]
point = env["point"]

w, rho, z, b = (
    env[k] for k in ("w", "rho", "z", "b")
)

H = ns["H"]
B = ns["B"]

print("\nSTAGE 1: symbol provenance", flush=True)

if "D" in ns:
    print("Exported D =", ns["D"], flush=True)
    print(
        "Exported D symbols =",
        ns["D"].free_symbols,
        flush=True
    )

print("Exported D will not be used.")
print("Canonical D is defined exclusively as {B,H}.")

print("\nSTAGE 2: exact witness", flush=True)

a = S.Integer(18322656640)
c = S.Integer(-3540779105575)
d = S.Integer(140523219354001)

disc = c**2 - 4*a*d
assert disc > 0

t = (-c + S.sqrt(disc))/(2*a)

assert t.is_positive is True
assert S.simplify(a*t**2+c*t+d) == 0

rv = S.sqrt(5)
zv = S.sqrt(t)

bv = -(
    12544*rv**4
    + 645792*rv**2
    + 8311689
)/(59582*rv*zv)

witness = {
    w: S.Integer(1),
    rho: rv,
    z: zv,
    b: bv
}

canonical_point = {
    k: S.simplify(v.subs(witness))
    for k, v in point.items()
}

print("PASS: exact witness reconstructed")

print("\nSTAGE 3: verify canonical constraints", flush=True)

def at(expr):
    return S.cancel(expr.subs(
        canonical_point, simultaneous=True
    ))

required = (
    "phi1", "phi2", "chi", "psi",
    "theta", "A", "B", "Q", "H"
)

for name in required:
    residual = S.simplify(at(ns[name]))
    print(name, "=", residual, flush=True)
    assert residual == 0, (
        "STOP: witness residual", name
    )

print("PASS: nine canonical conditions")

print("\nSTAGE 4: Hamiltonian vector field", flush=True)

coords = [x for x, p in pairs]
momenta = [p for x, p in pairs]
variables = coords + momenta

assert len(variables) == 22
assert len(set(variables)) == 22

# Hamiltonian vector field:
# X_H = (H_p, -H_x)

X = (
    [S.diff(H, p) for p in momenta]
    + [-S.diff(H, x) for x in coords]
)

X0 = []

for i, expression in enumerate(X, 1):

    value = S.simplify(at(expression))
    X0.append(value)

    print(
        "Vector component",
        i, "of", len(X),
        "complete",
        flush=True
    )

print("PASS: exact Hamiltonian vector field")

print("\nSTAGE 5: first derivative of B", flush=True)

gradB = [S.diff(B, v) for v in variables]

gradB0 = [
    S.simplify(at(g)) for g in gradB
]

D0 = S.simplify(sum(
    g*x for g, x in zip(gradB0, X0)
))

print("Canonical D =", D0, flush=True)
assert D0 == 0

print("PASS: canonical D vanishes")

print("\nSTAGE 6: second derivative of B", flush=True)

# Exact identity:
#
# X_H(X_H(B)) =
# X_H^T Hess(B) X_H
# + grad(B)^T (Jacobian(X_H)) X_H
#
# Differentiate before phase-space substitution.

active = [
    i for i, value in enumerate(X0)
    if value != 0
]

print("Active vector components:", len(active))

term1 = S.Integer(0)
term2 = S.Integer(0)

for i in active:

    for j in active:

        derivative = S.diff(
            gradB[i], variables[j]
        )

        if derivative == 0:
            continue

        term1 += (
            X0[i] * X0[j] * at(derivative)
        )

    print(
        "Hessian row", i,
        "complete",
        flush=True
    )

term1 = S.simplify(term1)

print("Hessian contribution =", term1, flush=True)

for i, gradient in enumerate(gradB0):

    if gradient == 0:
        continue

    directional = S.Integer(0)

    for j in active:

        derivative = S.diff(
            X[i], variables[j]
        )

        if derivative == 0:
            continue

        directional += X0[j]*at(derivative)

    term2 += gradient*directional

    print(
        "Vector derivative row", i,
        "complete",
        flush=True
    )

term2 = S.simplify(term2)

print(
    "Vector-field contribution =",
    term2,
    flush=True
)

print("\nSTAGE 7: exact preservation residual", flush=True)

J = S.simplify(term1 + term2)

print("J = {D,H} =", J, flush=True)
print("Numerical diagnostic =", S.N(J, 30))

print("\nSTAGE 8: exact algebraic classification")

# Minimal polynomial distinguishes an exact
# algebraic zero from a nonzero algebraic value.

s = S.Symbol("s")

minimal = S.Poly(
    S.minimal_polynomial(J, s),
    s,
    domain=S.QQ
)

print("Minimal polynomial =", minimal.as_expr())

if minimal.degree() == 1 and minimal.nth(0) == 0:

    assert J == 0 or J.equals(0) is True

    print("CERTIFIED: J = 0")
    print("D PRESERVATION HOLDS AT WITNESS")

elif minimal.nth(0) != 0:

    print("CERTIFIED: J != 0")
    print("D PRESERVATION OBSTRUCTION AT WITNESS")
    print("PRIMARY MULTIPLIER REMOVAL: IMPOSSIBLE")
    print("Subject to reproduced R29BO primary brackets")

else:

    raise RuntimeError(
        "STOP: exact classification unresolved"
    )

print("\n===== R29BS SUMMARY =====")
print("CANONICAL WITNESS: PASS")
print("FIRST HAMILTONIAN DERIVATIVE: PASS")
print("SECOND HAMILTONIAN DERIVATIVE: CLASSIFIED")
print("EXPORTED D PROVENANCE: OPEN")
print("UNRESTRICTED DIRAC CLOSURE: OPEN")
print("PHYSICAL VALIDATION: NOT CLAIMED")
print("ELAPSED SECONDS:",
      round(perf_counter()-start, 3))
