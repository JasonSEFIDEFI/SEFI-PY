import sympy as S
from pathlib import Path
from time import perf_counter

start = perf_counter()

print("=== CP098-T90C-R29BR ===", flush=True)
print("EXACT CANONICAL WITNESS ADMISSIBILITY", flush=True)

folder = Path(__file__).parent

source_path = folder / "CP098_T90C_R29BO.py"
source = source_path.read_text()

marker = 'print("STAGE 1: verify family"'

assert source.count(marker) == 1

env = {
    "__name__": "r29br_reconstruction",
    "__file__": str(source_path)
}

exec(
    compile(source.split(marker)[0],
            str(source_path), "exec"),
    env
)

S = env["S"]
ns = env["ns"]
point = env["point"]

w, rho, z, b = (
    env[k] for k in ("w", "rho", "z", "b")
)

print("\nSTAGE 1: reconstruct exact witness", flush=True)

A = S.Integer(18322656640)
B = S.Integer(-3540779105575)
C = S.Integer(140523219354001)

Delta = B**2 - 4*A*C

assert Delta > 0

t = (-B + S.sqrt(Delta))/(2*A)

assert t.is_positive is True
assert S.simplify(A*t**2+B*t+C) == 0

wv = S.Integer(1)
rv = S.sqrt(5)
zv = S.sqrt(t)

bv = -(
    12544*rv**4*wv**4
    + 645792*rv**2*wv**2
    + 8311689
)/(59582*rv*wv**2*zv)

witness = {
    w: wv,
    rho: rv,
    z: zv,
    b: bv
}

print("w =", wv)
print("rho =", rv)
print("z =", zv)
print("b =", bv)

print("PASS: exact algebraic witness")

print("\nSTAGE 2: canonical phase-space point", flush=True)

canonical_point = {
    key: S.simplify(value.subs(witness))
    for key, value in point.items()
}

for key, value in canonical_point.items():
    print(key, "=", value, flush=True)

print("\nSTAGE 3: available constraint inventory", flush=True)

candidates = (
    "phi1", "phi2", "chi", "psi",
    "theta", "A", "B", "Q",
    "D", "H", "Hc", "H_c"
)

for name in candidates:

    if name not in ns:
        print(name, ": NOT EXPORTED")
        continue

    expression = ns[name]

    if not isinstance(expression, S.Expr):
        print(name, ": NOT A SCALAR EXPRESSION")
        continue

    print(
        name,
        "| free symbols:",
        sorted(map(str, expression.free_symbols)),
        flush=True
    )

print("\nSTAGE 4: exact constraint residuals", flush=True)

required = ("phi1", "phi2", "chi", "psi", "B")

failures = []
unresolved = []

for name in candidates:

    expression = ns.get(name)

    if not isinstance(expression, S.Expr):
        continue

    residual = S.simplify(
        S.cancel(
            expression.subs(point).subs(witness)
        )
    )

    print(name, "=", residual, flush=True)

    if residual == 0:
        print("ZERO:", name, flush=True)

    elif residual.is_zero is False:
        print("NONZERO:", name, flush=True)

        if name in required:
            failures.append(name)

    else:
        print("UNRESOLVED:", name, flush=True)

        if name in required:
            unresolved.append(name)

print("\nSTAGE 5: verify mandatory subset", flush=True)

assert all(name in ns for name in required)
assert not failures, ("STOP: nonzero residuals", failures)
assert not unresolved, ("STOP: unresolved residuals", unresolved)

print("PASS: five selected canonical constraints")

print("\nSTAGE 6: reconstruct D at witness", flush=True)

D_family = env["bracket_at"](ns["B"], ns["H"])

D_witness = S.simplify(
    D_family.subs(witness)
)

print("Canonical D =", D_witness)

assert D_witness == 0

print("PASS: canonical D vanishes exactly")

print("\n===== R29BR SUMMARY =====")
print("EXACT WITNESS: PASS")
print("SELECTED CANONICAL CONSTRAINTS: PASS")
print("CANONICAL D: PASS")
print("COMPLETE CONSTRAINT ADMISSIBILITY: OPEN")
print("Q PRESERVATION: NOT IMPOSED")
print("HAMILTONIAN PRESERVATION: OPEN")
print("FULL DIRAC CLOSURE: OPEN")
print("PHYSICAL VALIDATION: NOT CLAIMED")
print(
    "ELAPSED SECONDS:",
    round(perf_counter()-start, 3),
    flush=True
)
