import sympy as S
from pathlib import Path
from functools import lru_cache
from time import perf_counter

start = perf_counter()

print("=== CP098-T90C-R29BT ===", flush=True)
print("INDEPENDENT DIRECT BRACKET VERIFICATION")

folder = Path(__file__).parent
path = folder / "CP098_T90C_R29BO.py"

source = path.read_text()
marker = 'print("STAGE 1: verify family"'

assert source.count(marker) == 1

env = {
    "__name__": "r29bt_definitions",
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
phi1 = ns["phi1"]
phi2 = ns["phi2"]

print("\nSTAGE 1: exact algebraic witness", flush=True)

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

@lru_cache(maxsize=None)
def at(expr):

    if expr == 0:
        return S.Integer(0)

    return S.simplify(
        S.cancel(
            expr.subs(
                canonical_point,
                simultaneous=True
            )
        )
    )

@lru_cache(maxsize=None)
def derivative(expr, variable):

    return S.diff(expr, variable)

@lru_cache(maxsize=None)
def derivative_at(expr, variable):

    return at(derivative(expr, variable))

def pb_at(f, g):

    result = S.Integer(0)

    for x, p in pairs:

        result += (
            derivative_at(f, x)
            * derivative_at(g, p)
            - derivative_at(f, p)
            * derivative_at(g, x)
        )

    return S.simplify(result)

print("PASS: witness reconstructed")

print("\nSTAGE 2: canonical conditions", flush=True)

for name in (
    "phi1", "phi2", "chi", "psi",
    "theta", "A", "B", "Q", "H"
):

    residual = at(ns[name])

    print(name, "=", residual, flush=True)

    assert residual == 0, (
        "STOP: nonzero residual", name
    )

print("PASS: nine selected conditions")

print("\nSTAGE 3: direct first bracket", flush=True)

D0 = pb_at(B, H)

print("D =", D0, flush=True)

assert D0 == 0

print("PASS: D=0")

print("\nSTAGE 4: direct primary generator actions")

variables = [
    variable
    for pair in pairs
    for variable in pair
]

assert len(variables) == 22
assert len(set(variables)) == 22

# Determine generator actions directly from
# canonical brackets, not hand-coded formulas.

actions = {}

for label, generator in (
    ("phi1", phi1),
    ("phi2", phi2),
    ("H", H)
):

    actions[label] = {
        v: pb_at(v, generator)
        for v in variables
    }

    active = [
        v for v, value in actions[label].items()
        if value != 0
    ]

    print(
        label,
        "active components:",
        len(active),
        flush=True
    )

print("\nSTAGE 5: required canonical D derivatives")

needed = [
    v for v in variables
    if any(
        actions[label][v] != 0
        for label in actions
    )
]

gradD = {}

for i, v in enumerate(needed, 1):

    # Differentiate the unrestricted bracket
    # using the canonical product rule.

    gradD[v] = S.simplify(
        pb_at(derivative(B, v), H)
        + pb_at(B, derivative(H, v))
    )

    print(
        "Derivative",
        i, "of", len(needed),
        "|", v,
        "| complete",
        flush=True
    )

print("\nSTAGE 6: reconstruct nested brackets")

results = {}

for label in ("phi1", "phi2", "H"):

    results[label] = S.simplify(sum(
        gradD[v]*actions[label][v]
        for v in needed
    ))

    print(
        "{D," + label + "} =",
        results[label],
        flush=True
    )

K1 = results["phi1"]
K2 = results["phi2"]
J = results["H"]

assert K1 == 0, "STOP: first bracket differs"
assert K2 == 0, "STOP: second bracket differs"

print("PASS: both primary brackets vanish")

print("\nSTAGE 7: compare R29BS exactly")

r = S.sqrt(49457608917137985)

J_reference = (
    -1069650958172500815*S.sqrt(31)
    + 581881489*S.sqrt(1533185876431277535)
)/(
    35500147240*S.sqrt(7*r+3684473575)
)

difference = S.simplify(J-J_reference)

print("Difference from R29BS =", difference)

assert difference == 0

print("PASS: exact independent agreement")

print("\nSTAGE 8: certify nonzero residual")

s = S.Symbol("s")

minimal = S.Poly(
    S.minimal_polynomial(J, s),
    s,
    domain=S.QQ
)

assert minimal.nth(0) != 0

print("Minimal polynomial =", minimal.as_expr())
print("Numerical diagnostic =", S.N(J, 30))

print("CERTIFIED: J != 0")

print("\nSTAGE 9: multiplier obstruction")

lambda1, lambda2 = S.symbols(
    "lambda1 lambda2", real=True
)

preservation = S.simplify(
    J + lambda1*K1 + lambda2*K2
)

assert S.simplify(preservation-J) == 0
assert lambda1 not in preservation.free_symbols
assert lambda2 not in preservation.free_symbols

print("PASS: preservation residual multiplier-independent")

print("\n===== R29BT SUMMARY =====")
print("SELECTED CANONICAL CONDITIONS: PASS")
print("CANONICAL D: PASS")
print("DIRECT PRIMARY BRACKETS: PASS")
print("INDEPENDENT R29BS AGREEMENT: PASS")
print("EXACT NONZERO RESIDUAL: CERTIFIED")
print("RESTRICTED WITNESS OBSTRUCTION: CERTIFIED")
print("COMPLETE CONSTRAINT CLASSIFICATION: OPEN")
print("EXPORTED D PROVENANCE: OPEN")
print("UNRESTRICTED DIRAC CLOSURE: OPEN")
print("PHYSICAL VALIDATION: NOT CLAIMED")
print("ELAPSED SECONDS:",
      round(perf_counter()-start, 3))
