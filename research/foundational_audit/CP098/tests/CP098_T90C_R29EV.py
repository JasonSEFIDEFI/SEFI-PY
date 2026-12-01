import sympy as S
import hashlib
import contextlib
import io

from pathlib import Path
from time import perf_counter
from math import factorial

start = perf_counter()

print("===== CP098 R29EV =====")
print("EXACT ALGEBRAIC HIGHER-ORDER JET")
print("SymPy:", S.__version__)

directory = Path(__file__).resolve().parent

sources = {
    "ET": (
        "c94a9a5212fea389a0e365cae059f9"
        "e33f017eeeb6467226778321192d2f5636"
    ),
    "EU": (
        "cdf5d32ddeda4a5915e3c6dde09b34"
        "ccb72bdf6e295f36c2330aee54d1314faf"
    )
}

print("\nSTAGE 1: verified source reconstruction")

for name, expected in sources.items():

    path = directory / (
        f"CP098_T90C_R29{name}.py"
    )

    assert hashlib.sha256(
        path.read_bytes()
    ).hexdigest() == expected

    print(f"PASS: {name} source integrity")

source = directory / "CP098_T90C_R29EU.py"

code = source.read_text()

marker = 'print("\\nSTAGE 9: interpretation stop-gate")'

assert code.count(marker) == 1

env = {
    "__file__": str(source),
    "__name__": "__main__"
}

with contextlib.redirect_stdout(io.StringIO()):
    exec(
        compile(
            code.split(marker, 1)[0],
            str(source),
            "exec"
        ),
        env
    )

assert env["existence_certified"]
assert len(env["admissible"]) == 1

mp, interval, gamma_mod = env["admissible"][0]

assert mp.degree() == 11
assert mp.is_irreducible

print("PASS: exact EU state reconstructed")
print("Minimal polynomial:", mp.as_expr())
print("Isolating interval:", interval)

# EU -> ET -> ES -> ER source environments.

et = env["env"]
es = et["env"]
er = es["env"]

variables = er["variables"]
rates = er["rates"]

k, n, w, ps, pw = (
    er[x] for x in
    ("k", "n", "w", "ps", "pw")
)

alpha, gamma = (
    er[x] for x in
    ("alpha", "gamma")
)

D8 = er["D8"]
J8 = er["J8"]
E7 = er["E7"]
R7 = er["R7"]

d_canonical = er["d_canonical"]

assert len(variables) == 7

print("PASS: seven-variable field recovered")


print("\nSTAGE 2: exact algebraic field")

# Represent Q(N*) using polynomial residues
# modulo the irreducible degree-eleven factor.

x = mp.gen

zero = S.Poly(0, x, domain=S.QQ)
one = S.Poly(1, x, domain=S.QQ)


def constant(value):

    return S.Poly(
        value, x, domain=S.QQ
    ).rem(mp)


def add(a, b):

    return (a+b).rem(mp)


def mul(a, b):

    return (a*b).rem(mp)


def inv(a):

    assert not a.is_zero
    assert a.gcd(mp).degree() == 0

    return S.invert(a, mp).rem(mp)


def scale(a, value):

    return mul(a, constant(value))


N0 = constant(x)

G0 = gamma_mod.rem(mp)

initial = {
    k: constant(S.Rational(1, 4)),
    n: N0,
    alpha: zero,
    gamma: G0,
    w: constant(S.Rational(1, 4)),
    ps: zero,
    pw: zero
}

assert set(initial) == set(variables)

assert mul(N0, inv(N0)) == one
assert mul(G0, inv(G0)) == one

print("PASS: algebraic field arithmetic")


print("\nSTAGE 3: truncated Taylor arithmetic")

ORDER = 4


def jconst(value):

    return [value]+[zero]*ORDER


def jadd(a, b):

    return [
        add(ai, bi)
        for ai, bi in zip(a, b)
    ]


def jmul(a, b):

    result = [zero]*(ORDER+1)

    for i in range(ORDER+1):

        for j in range(i+1):

            result[i] = add(
                result[i],
                mul(a[j], b[i-j])
            )

    return result


def jinv(a):

    result = [inv(a[0])]+[zero]*ORDER

    for i in range(1, ORDER+1):

        total = zero

        for j in range(1, i+1):

            total = add(
                total,
                mul(a[j], result[i-j])
            )

        result[i] = -mul(
            result[0], total
        )

    return result


def jpow(a, exponent):

    exponent = int(exponent)

    if exponent < 0:

        return jpow(
            jinv(a), -exponent
        )

    result = jconst(one)
    base = a

    while exponent:

        if exponent & 1:

            result = jmul(
                result, base
            )

        exponent //= 2

        if exponent:

            base = jmul(base, base)

    return result


def evaluate(expr, values, cache):

    expr = S.sympify(expr)

    if expr in cache:

        return cache[expr]

    if expr in values:

        result = values[expr]

    elif expr.is_Rational:

        result = jconst(
            constant(expr)
        )

    elif expr.is_Add:

        result = jconst(zero)

        for arg in expr.args:

            result = jadd(
                result,
                evaluate(arg, values, cache)
            )

    elif expr.is_Mul:

        result = jconst(one)

        for arg in expr.args:

            result = jmul(
                result,
                evaluate(arg, values, cache)
            )

    elif expr.is_Pow:

        base, exponent = expr.args

        assert exponent.is_Integer, expr

        result = jpow(
            evaluate(base, values, cache),
            exponent
        )

    else:

        raise ValueError(
            f"Unsupported expression: {expr}"
        )

    cache[expr] = result

    return result


trial = [one, N0, G0, zero, one]

assert jmul(trial, jinv(trial)) == jconst(one)

print("PASS: exact truncated series inversion")


print("\nSTAGE 4: reconstruct trajectory jet")

jets = {
    variable: jconst(initial[variable])
    for variable in variables
}

for order in range(ORDER):

    t = perf_counter()

    cache = {}

    derivatives = [
        evaluate(rate, jets, cache)[order]
        for rate in rates
    ]

    for variable, derivative in zip(
        variables, derivatives
    ):

        jets[variable][order+1] = scale(
            derivative,
            S.Rational(1, order+1)
        )

    print(
        "Completed exact Taylor order",
        order+1,
        f"({perf_counter()-t:.3f}s)",
        flush=True
    )

odd = {alpha, ps, pw}

for variable in variables:

    for order, coefficient in enumerate(
        jets[variable]
    ):

        forbidden = (
            order % 2 == 0
            if variable in odd
            else order % 2 == 1
        )

        if forbidden:

            assert coefficient.is_zero, (
                variable, order
            )

print("PASS: trajectory reversing symmetry")


print("\nSTAGE 5: Gram reconstruction")

cache = {}

djet = evaluate(D8, jets, cache)
bjet = evaluate(J8, jets, cache)

rjet = jadd(
    jmul(jets[gamma], djet),
    [
        -value
        for value in jmul(bjet, bjet)
    ]
)

assert djet[0].is_zero
assert bjet[0].is_zero
assert rjet[0].is_zero

print("PASS: exact initial Gram realizability")
print("PASS: rank-two initial geometry")


print("\nSTAGE 6: compatibility jet")

canonical_djet = evaluate(
    d_canonical, jets, cache
)

# Creg = canonical d' - reconstructed d'.
#
# A fourth-order jet of d gives a
# third-order jet of Creg.

cjet = []

for order in range(ORDER):

    coefficient = add(
        canonical_djet[order],
        -scale(djet[order+1], order+1)
    )

    cjet.append(coefficient)

for order, coefficient in enumerate(cjet):

    print(
        "Compatibility derivative order",
        order,
        "zero =", coefficient.is_zero
    )

assert cjet[0].is_zero
assert cjet[1].is_zero
assert cjet[2].is_zero

third = scale(
    cjet[3], factorial(3)
)

print("PASS: exact EU compatibility regression")
print("PASS: second derivative vanishes")

print(
    "Third derivative polynomial remainder:",
    third.as_expr()
)


print("\nSTAGE 7: independent conservation test")

energy = evaluate(
    E7, jets, cache
)

assert energy[1].is_zero
assert energy[2].is_zero
assert energy[3].is_zero

fourth_energy = scale(
    energy[4], factorial(4)
)

assert add(
    fourth_energy,
    mul(N0, third)
).is_zero

print(
    "PASS: exact fourth-order "
    "energy compatibility identity"
)

print("E'''' = -N*Creg'''")

assert all(
    coefficient.is_zero
    for coefficient in rjet[:4]
)

assert add(
    scale(rjet[4], factorial(4)),
    mul(G0, third)
).is_zero

print(
    "PASS: independent fourth-order "
    "Gram propagation identity"
)


print("\nSTAGE 8: exact algebraic classification")

if third.is_zero:

    survives = True

    print(
        "SURVIVES: third differentiated "
        "compatibility vanishes exactly."
    )

else:

    survives = False

    assert third.gcd(mp).degree() == 0

    print(
        "EXCLUDED: third differentiated "
        "compatibility is nonzero."
    )

    print(
        "PASS: exact nonvanishing "
        "certificate by polynomial GCD"
    )

    sign = env["sign_at_isolated_root"](
        third.as_expr(),
        mp,
        interval
    )

    assert sign in (-1, 1)

    print("Exact third derivative sign:", sign)

    midpoint = sum(interval)/2

    print(
        "Approximate third derivative:",
        S.N(
            third.as_expr().subs(x, midpoint),
            15
        )
    )


print("\nSTAGE 9: interpretation stop-gate")

print(
    "The EU algebraic existence theorem "
    "remains valid regardless of this result."
)

print(
    "Finite-order compatibility does not "
    "establish persistent existence."
)

print(
    "Any exclusion applies to the "
    "specific isolated algebraic state."
)

print(
    "The continuous parameter domain "
    "remains incompletely classified."
)

print("\n===== R29EV SUMMARY =====")

print("SOURCE INTEGRITY: PASS")
print("EXACT ALGEBRAIC FIELD: PASS")
print("TAYLOR ARITHMETIC: PASS")
print("FOURTH-ORDER TRAJECTORY JET: PASS")
print("REVERSING SYMMETRY: PASS")
print("INITIAL GRAM REALIZABILITY: PASS")
print("EU COMPATIBILITY REGRESSION: PASS")
print("SECOND DERIVATIVE: ZERO")
print("THIRD DERIVATIVE ZERO:", survives)
print("ENERGY PROPAGATION: PASS")
print("GRAM PROPAGATION: PASS")
print("HIGHER SURVIVOR:", survives)
print("PERSISTENT EXISTENCE: OPEN")
print("GLOBAL CLASSIFICATION: OPEN")
print("PHYSICAL VALIDATION: NOT CLAIMED")

print(
    "ELAPSED SECONDS:",
    f"{perf_counter()-start:.3f}"
)
