import sympy as S
import hashlib
import contextlib
import io

from pathlib import Path
from time import perf_counter

start = perf_counter()

print("===== CP098 R29ES =====")
print("UNIFIED GRAM COMPATIBILITY CLASSIFICATION")
print("SymPy:", S.__version__)


def red(expr):
    return S.factor(S.cancel(expr))


def check(label, expr):

    t = perf_counter()
    result = red(expr)

    assert result == 0, (label, result)

    print(
        f"PASS: {label} "
        f"({perf_counter()-t:.3f}s)",
        flush=True
    )


print("\nSTAGE 1: verified source reconstruction")

directory = Path(__file__).resolve().parent

sources = {
    "EP": (
        "80fad6fc6e819b5ae78143da952adce"
        "766e6f64c32f7195f692ed215b6e80fa8"
    ),
    "ER": (
        "0315f3908f8b460764dbfc907fb9ff19"
        "e7e76d9229d8e3cb502fd11249d393df"
    )
}

for name, expected in sources.items():

    path = directory / (
        f"CP098_T90C_R29{name}.py"
    )

    assert hashlib.sha256(
        path.read_bytes()
    ).hexdigest() == expected

    print(f"PASS: {name} source integrity")

source = directory / "CP098_T90C_R29ER.py"

code = source.read_text()

marker = 'print("\\nSTAGE 8: exact EQ boundary regression")'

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

k, n, w, ps, pw = (
    env[x] for x in
    ("k", "n", "w", "ps", "pw")
)

alpha, gamma = (
    env[x] for x in
    ("alpha", "gamma")
)

variables = env["variables"]
rates = env["rates"]

B8 = env["B8"]
J8 = env["J8"]
D8 = env["D8"]

Creg = env["Creg"]
R7 = env["R7"]
E7 = env["E7"]

direction = env["direction"]
reconstruct = env["reconstruct"]

lam = red(
    reconstruct(env["lam"])
)

print("PASS: regularized field reconstructed")


print("\nSTAGE 2: structural chart equivalence")

a, l, g, z, v, zdot = S.symbols(
    "a l g z v zdot",
    real=True
)

gdot = 2*g*(2*a+l-z)

b_value = g*z

b_derivative = (
    gdot*z+g*zdot
)

d_required = (
    (3*a+2*l)*b_value
    +g*v-b_derivative
)

C_open = (
    v+z**2-a*z-zdot
)

check(
    "regularized d versus open compatibility",
    d_required-g*z**2-g*C_open
)

check(
    "unified Gram compatibility identity",
    g*d_required-b_value**2
    -g**2*C_open
)

print("R7 = gamma^2*C7")

print(
    "On gamma>0, Gram realizability "
    "is equivalent to EP compatibility."
)


print("\nSTAGE 3: reflection-fixed reduction")

fixed = {
    alpha: S.Integer(0),
    ps: S.Integer(0),
    pw: S.Integer(0)
}

odd = {alpha, ps, pw}


def at_fixed(expr):

    return red(
        S.sympify(expr).subs(
            fixed,
            simultaneous=True
        )
    )


check(
    "symmetric b reconstruction",
    at_fixed(J8)
)

Dsym = at_fixed(D8)

check(
    "symmetric Gram compatibility",
    at_fixed(R7)-gamma*Dsym
)

check(
    "symmetric final compatibility",
    at_fixed(Creg)
)

velocity = [
    at_fixed(dx)
    for dx in rates
]

for x, dx in zip(
    variables, velocity
):

    if x not in odd:

        check(
            f"symmetric even velocity {x}",
            dx
        )

print(
    "At reflection-fixed states:"
)

print("b_star = 0")
print("R7 = gamma*d_star")
print("Creg = 0")

print(
    "For gamma>0, Gram compatibility "
    "requires d_star=0."
)


print("\nSTAGE 4: compact higher derivative")

# Creg = d_canonical - direction(D8).
#
# Compute its first derivative using
# the Hessian of D8 and the field Jacobian.
#
# This avoids globally expanding Creg.

d_canonical = env["d_canonical"]

gradient = [
    S.diff(D8, x)
    for x in variables
]

gradient_fixed = [
    at_fixed(expr)
    for expr in gradient
]

acceleration = []

for dx in rates:

    acceleration.append(
        sum(
            at_fixed(S.diff(dx, x))*v
            for x, v in zip(
                variables, velocity
            )
            if x in odd
        )
    )

for x, value in zip(
    variables, acceleration
):

    if x in odd:

        check(
            f"symmetric odd acceleration {x}",
            value
        )

terms = []

for i, x in enumerate(variables):

    if x in odd:

        terms.append(
            at_fixed(
                S.diff(d_canonical, x)
            )*velocity[i]
        )

for i, x in enumerate(variables):

    if x not in odd:

        terms.append(
            -gradient_fixed[i]
            *acceleration[i]
        )

for i, x in enumerate(variables):

    if x not in odd:
        continue

    for j, y in enumerate(variables):

        if y not in odd:
            continue

        terms.append(
            -velocity[i]
            *at_fixed(
                S.diff(gradient[i], y)
            )
            *velocity[j]
        )

Cdot_sym = sum(terms)

print(
    "Compact derivative terms:",
    len(terms)
)

print(
    "Compact derivative operation count:",
    S.count_ops(Cdot_sym)
)

assert Cdot_sym.free_symbols <= {
    k, n, gamma, w
}

print(
    "PASS: reflection-reduced "
    "higher compatibility constructed"
)


print("\nSTAGE 5: exact ER boundary regression")

boundary = {
    k: S.Integer(3),
    n: S.Integer(4),
    w: S.Integer(1),
    gamma: S.Integer(0)
}

check(
    "ER boundary reconstructed d",
    Dsym.subs(boundary)
    -S.Rational(
        633296532474730535,
        1311236619269832704
    )
)

check(
    "ER boundary higher derivative",
    Cdot_sym.subs(boundary)
    -S.Rational(
        151975168122528419766344445,
        27519918812828314396786688
    )
)

print("PASS: independent ER boundary regression")


print("\nSTAGE 6: exact algebraic arithmetic")


def algebraic_reduce(expr, mp):

    numerator, denominator = S.fraction(
        S.cancel(expr)
    )

    pn = S.Poly(
        numerator,
        gamma,
        domain=S.QQ
    )

    pd = S.Poly(
        denominator,
        gamma,
        domain=S.QQ
    ).rem(mp)

    assert not pd.is_zero

    assert pd.gcd(mp).degree() == 0

    inverse = S.invert(pd, mp)

    return (
        pn.rem(mp)*inverse
    ).rem(mp)


# Minimal polynomials from the verified EP log.
# Reconstruct them directly and verify against
# the independent regularized representation.

records = [
    (
        S.Rational(1, 2),
        S.Integer(4),
        S.Rational(1, 2),
        43984571707,
        4518698880,
        152618571751828103,
        68923677867048960
    ),
    (
        S.Rational(1, 2),
        S.Integer(16),
        S.Rational(1, 2),
        80096063945,
        9441602048,
        8121069981118775527,
        1728152166063931392
    ),
    (
        S.Rational(1, 2),
        S.Integer(16),
        S.Integer(1),
        102501779405,
        16118599296,
        359844120260947613,
        245856866113093632
    ),
    (
        S.Integer(1),
        S.Integer(4),
        S.Rational(1, 2),
        589491801395,
        64474397184,
        21891120668472773405,
        3933709857809498112
    ),
    (
        S.Integer(1),
        S.Integer(16),
        S.Integer(1),
        1045495055575,
        169948836864,
        11675164410301588709,
        20737825992767176704
    ),
    (
        S.Integer(3),
        S.Integer(1),
        S.Rational(1, 2),
        105565286825,
        4945782656,
        110112666708131967,
        75437983285706752
    ),
    (
        S.Integer(3),
        S.Integer(4),
        S.Integer(1),
        168085826005,
        12454067968,
        633296532474730535,
        379923598166720512
    )
]

print(
    "PASS: seven EP algebraic "
    "records reconstructed"
)


print("\nSTAGE 7: exact higher preservation")

counts = {
    "candidates": 0,
    "gram_compatible": 0,
    "higher_exclusions": 0,
    "higher_survivors": 0
}

survivors = []

for record in records:

    K, N, IW, p, q, r, t = record

    line = {
        k: K,
        n: N,
        w: IW
    }

    mp = S.Poly(
        gamma**2
        +S.Rational(p, q)*gamma
        -S.Rational(r, t),
        gamma,
        domain=S.QQ
    )

    assert mp.is_irreducible

    roots = [
        root
        for root in mp.real_roots()
        if root > 0
    ]

    assert len(roots) == 1

    root = roots[0]

    counts["candidates"] += 1

    d_remainder = algebraic_reduce(
        Dsym.subs(line),
        mp
    )

    assert d_remainder.is_zero

    counts["gram_compatible"] += 1

    higher_remainder = algebraic_reduce(
        Cdot_sym.subs(line),
        mp
    )

    print("\nExact EP candidate")
    print("K =", K)
    print("N =", N)
    print("IW =", IW)

    print(
        "gamma approximate =",
        S.N(root, 15)
    )

    print(
        "Minimal polynomial:",
        mp.as_expr()
    )

    print("d_star = 0: exact")
    print("R7 = 0: exact")
    print("Creg = 0: symmetry")

    print(
        "Creg' remainder:",
        higher_remainder.as_expr()
    )

    print(
        "Creg' approximate:",
        S.N(
            higher_remainder.as_expr().subs(
                gamma, root
            ),
            15
        )
    )

    if higher_remainder.is_zero:

        counts["higher_survivors"] += 1

        survivors.append(record)

        print(
            "SURVIVES: higher preservation open"
        )

    else:

        counts["higher_exclusions"] += 1

        print(
            "EXCLUDED: exact higher "
            "compatibility obstruction"
        )


print("\nSTAGE 8: continuous symmetric structure")

numerator, denominator = S.fraction(
    Dsym
)

poly = S.Poly(
    numerator,
    gamma
)

print(
    "Symmetric d_star numerator degree:",
    poly.degree()
)

print(
    "Symmetric denominator:",
    denominator
)

assert not denominator.has(gamma)

print(
    "PASS: symmetric compatibility "
    "regular at gamma=0"
)

print(
    "The symmetric open-chart locus "
    "is determined by d_star=0."
)

print(
    "At gamma=0, PSD instead requires "
    "d_star>=0."
)

print(
    "Rank-two boundary requires d_star>0."
)


print("\nSTAGE 9: classification audit")

for key, value in counts.items():

    print(f"{key}: {value}")

assert counts["candidates"] == 7

assert counts["gram_compatible"] == 7

assert (
    counts["higher_exclusions"]
    +counts["higher_survivors"]
    ==7
)

print("Surviving records:", survivors)

print("PASS: complete EP candidate audit")


print("\nSTAGE 10: interpretation stop-gate")

print(
    "Open-chart compatibility and "
    "regularized Gram compatibility "
    "are structurally equivalent."
)

print(
    "Exact exclusions apply only to "
    "the tested algebraic states."
)

print(
    "The continuous positive parameter "
    "domain remains unclassified."
)

print(
    "No persistent canonical trajectory "
    "has been established."
)

print("\n===== R29ES SUMMARY =====")

print("SOURCE INTEGRITY: PASS")
print("STRUCTURAL CHART EQUIVALENCE: PASS")
print("REFLECTION-FIXED REDUCTION: PASS")
print("COMPACT HIGHER DERIVATIVE: PASS")
print("ER BOUNDARY REGRESSION: PASS")
print("EXACT ALGEBRAIC ARITHMETIC: PASS")
print("EP CANDIDATES:", counts["candidates"])
print("GRAM COMPATIBLE:", counts["gram_compatible"])
print("HIGHER EXCLUSIONS:", counts["higher_exclusions"])
print("HIGHER SURVIVORS:", counts["higher_survivors"])
print("SYMMETRIC STRUCTURE: PASS")
print("CONTINUOUS DOMAIN CLASSIFICATION: OPEN")
print("GLOBAL OBSTRUCTION: OPEN")
print("PERSISTENT EXISTENCE: OPEN")
print("PHYSICAL VALIDATION: NOT CLAIMED")

print(
    "ELAPSED SECONDS:",
    f"{perf_counter()-start:.3f}"
)
